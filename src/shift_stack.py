"""Matched-filter shift-and-stack engine (JAX + NumPy fallback) for faint KBOs."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Literal

import astropy.constants as const
import astropy.units as u
from astropy.coordinates import GeocentricTrueEcliptic, SkyCoord
from astropy.wcs import WCS
import numpy as np
from scipy.ndimage import maximum_filter, shift as ndimage_shift
from scipy.signal import fftconvolve

from src.model_router import enable_jax_cache

enable_jax_cache()

try:
    import jax
    import jax.numpy as jnp

    HAS_JAX = True
except ImportError:  # pragma: no cover - optional acceleration dependency
    jax = None  # type: ignore[assignment]
    jnp = None  # type: ignore[assignment]
    HAS_JAX = False


@dataclass(frozen=True)
class ShiftStackCandidate:
    """Single detected moving-source candidate from a shift-and-stack run."""

    x0_pix: float
    y0_pix: float
    vx_pix_per_hr: float
    vy_pix_per_hr: float
    snr: float
    clipped_snr: float
    flux: float
    flux_err: float
    n_valid_frames: int
    is_null_control: bool = False
    pos_epoch_frac: float = float("nan")
    median_epoch_snr: float = float("nan")


def opposition_angular_rate_arcsec_per_hr(distance_au: np.ndarray | float) -> np.ndarray:
    """Apparent retrograde angular rate (arcsec/hr) at opposition for a circular orbit.

    Uses ``astropy.constants`` (``GM_sun`` and ``au``) to compute:
    ``theta_dot = (v_earth / (1 AU)) * (1 - d^(-1/2)) / (d - 1)``.
    Valid for outer Solar System objects with ``distance_au > 1.0``.
    """
    d = np.asarray(distance_au, dtype=float)
    if np.any(d <= 1.0):
        raise ValueError("distance_au must be strictly greater than 1.0 AU.")

    v_earth = np.sqrt(const.GM_sun / const.au)
    omega_earth_rad_s = (v_earth / const.au).to_value(u.s**-1)
    omega_earth_arcsec_hr = omega_earth_rad_s * 206264.80624709636 * 3600.0
    rate = omega_earth_arcsec_hr * (1.0 - np.power(d, -0.5)) / (d - 1.0)
    return np.asarray(rate, dtype=float)


def jwst_l2_apparent_rate_arcsec_per_hr(
    distance_au: np.ndarray | float,
    solar_elongation_deg: float,
    l2_radius_au: float = 1.01,
) -> np.ndarray:
    """Apparent ecliptic retrograde rate (arcsec/hr; negative = prograde) from JWST at L2.

    Accounts for L2's co-orbital heliocentric speed (1 AU/yr at ``l2_radius_au = 1.01 AU``)
    and JWST's solar elongation ``solar_elongation_deg`` (typically 85--135 deg).
    """
    r = np.asarray(distance_au, dtype=float)
    if np.any(r <= l2_radius_au):
        raise ValueError("distance_au must exceed l2_radius_au.")

    eps_rad = np.deg2rad(float(solar_elongation_deg))
    cos_eps = float(np.cos(eps_rad))
    sin_eps = float(np.sin(eps_rad))

    # L2-to-target range via law of cosines: r^2 = r_L2^2 + Delta^2 + 2 r_L2 Delta cos(eps)
    delta = -l2_radius_au * cos_eps + np.sqrt(np.maximum(0.0, r**2 - (l2_radius_au * sin_eps) ** 2))
    sin_psi = (l2_radius_au * sin_eps) / r
    cos_psi = np.sqrt(np.maximum(0.0, 1.0 - sin_psi**2))

    # L2 co-rotates with Earth (same 1-yr angular rate omega_earth)
    omega_earth_rad_s = np.sqrt(const.GM_sun / (const.au**3)).to_value(u.s**-1)
    omega_body_rad_s = np.sqrt(const.GM_sun / ((r * const.au) ** 3)).to_value(u.s**-1)
    conv = 206264.80624709636 * 3600.0

    # Positive = retrograde (westward), negative = prograde (eastward)
    v_tan_retro = -omega_earth_rad_s * l2_radius_au * cos_eps - omega_body_rad_s * r * cos_psi
    return np.asarray((v_tan_retro / delta) * conv, dtype=float)


def build_velocity_grid(
    pixel_scale_arcsec: float,
    min_rate_arcsec_hr: float = 1.0,
    max_rate_arcsec_hr: float = 5.0,
    rate_step_arcsec_hr: float = 0.5,
    ecliptic_pa_deg: float = 180.0,
    half_angle_deg: float = 20.0,
    angle_step_deg: float = 10.0,
    null_control: bool = False,
) -> np.ndarray:
    """Construct a 2D trial pixel-velocity grid ``(N_vel, 2)`` in pixels/hour.

    When ``null_control=True``, rotates the velocity cone by 180 degrees
    (prograde / anti-opposition direction) to empirically calibrate the
    false-positive rate on the exact same noise and artifact field.
    """
    if pixel_scale_arcsec <= 0:
        raise ValueError("pixel_scale_arcsec must be positive.")

    rates_pix_hr = (
        np.arange(
            min_rate_arcsec_hr,
            max_rate_arcsec_hr + 0.5 * rate_step_arcsec_hr,
            rate_step_arcsec_hr,
            dtype=float,
        )
        / pixel_scale_arcsec
    )
    center_pa = (ecliptic_pa_deg + (180.0 if null_control else 0.0)) % 360.0
    angles_deg = np.arange(
        center_pa - half_angle_deg,
        center_pa + half_angle_deg + 0.5 * angle_step_deg,
        angle_step_deg,
        dtype=float,
    )
    angles_rad = np.deg2rad(angles_deg)

    grid: list[tuple[float, float]] = []
    for r in rates_pix_hr:
        for theta in angles_rad:
            grid.append((float(r * np.cos(theta)), float(r * np.sin(theta))))
    return np.asarray(grid, dtype=float)


def build_ecliptic_wcs_velocity_grid(
    ref_wcs: WCS,
    image_shape: tuple[int, int],
    min_rate_arcsec_hr: float = 1.5,
    max_rate_arcsec_hr: float = 5.0,
    rate_step_arcsec_hr: float = 0.5,
    half_angle_deg: float = 20.0,
    angle_step_deg: float = 10.0,
    null_control: bool = False,
) -> np.ndarray:
    """Build a WCS-accurate ecliptic retrograde (or prograde null-control) velocity grid.

    Uses ``GeocentricTrueEcliptic`` and ``ref_wcs`` at the image center so arbitrary
    CCD rotations and axis parities (such as DECam's 90-degree rotated CD matrix)
    are handled without manual sign assumptions.
    """
    height, width = image_shape
    xc, yc = width / 2.0, height / 2.0
    c0_icrs = ref_wcs.pixel_to_world(xc, yc)
    c0_ecl = c0_icrs.transform_to(GeocentricTrueEcliptic())
    cos_lat = float(np.cos(c0_ecl.lat.to_value(u.rad)))

    rates = np.arange(
        min_rate_arcsec_hr,
        max_rate_arcsec_hr + 0.5 * rate_step_arcsec_hr,
        rate_step_arcsec_hr,
        dtype=float,
    )
    center_angle_deg = 0.0 if null_control else 180.0
    angles_deg = np.arange(
        center_angle_deg - half_angle_deg,
        center_angle_deg + half_angle_deg + 0.5 * angle_step_deg,
        angle_step_deg,
        dtype=float,
    )

    grid: list[tuple[float, float]] = []
    for rate_as_hr in rates:
        for ang_deg in angles_deg:
            ang_rad = np.deg2rad(ang_deg)
            d_lon_as = (rate_as_hr * np.cos(ang_rad)) / max(cos_lat, 1e-6)
            d_lat_as = rate_as_hr * np.sin(ang_rad)
            c1_ecl = SkyCoord(
                lon=c0_ecl.lon + d_lon_as * u.arcsec,
                lat=c0_ecl.lat + d_lat_as * u.arcsec,
                frame=GeocentricTrueEcliptic(),
            )
            c1_icrs = c1_ecl.transform_to(c0_icrs.frame)
            x1, y1 = ref_wcs.world_to_pixel(c1_icrs)
            grid.append((float(x1 - xc), float(y1 - yc)))

    return np.asarray(grid, dtype=float)


def cluster_candidates_4d(
    candidates: list[ShiftStackCandidate],
    pos_tol_pix: float = 6.0,
    vel_tol_pix_hr: float = 4.0,
) -> list[ShiftStackCandidate]:
    """Collapse neighboring spatial and velocity-grid peaks via 4D greedy NMS."""
    ordered = sorted(candidates, key=lambda c: c.snr, reverse=True)
    kept: list[ShiftStackCandidate] = []
    for cand in ordered:
        duplicate = False
        for prev in kept:
            dpos = float(np.hypot(cand.x0_pix - prev.x0_pix, cand.y0_pix - prev.y0_pix))
            dvel = float(
                np.hypot(
                    cand.vx_pix_per_hr - prev.vx_pix_per_hr,
                    cand.vy_pix_per_hr - prev.vy_pix_per_hr,
                )
            )
            if dpos <= pos_tol_pix and dvel <= vel_tol_pix_hr:
                duplicate = True
                break
        if not duplicate:
            kept.append(cand)
    return kept


def gaussian_psf(fwhm_pix: float, size: int = 11) -> np.ndarray:
    """Create a unit-sum 2D circular Gaussian PSF kernel."""
    if size % 2 == 0 or size < 3:
        raise ValueError("PSF kernel size must be an odd integer >= 3.")
    if fwhm_pix <= 0:
        raise ValueError("fwhm_pix must be positive.")

    sigma = fwhm_pix / (2.0 * np.sqrt(2.0 * np.log(2.0)))
    half = size // 2
    yy, xx = np.mgrid[-half : half + 1, -half : half + 1]
    kernel = np.exp(-0.5 * (xx**2 + yy**2) / (sigma**2))
    return kernel / np.sum(kernel)


def compute_matched_filter_maps(
    images: np.ndarray,
    variances: np.ndarray,
    psf: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Compute per-exposure matched-filter maps ``(psi, phi, valid_mask)``.

    Follows the KBMOD matched-filter formulation (Whidden et al. 2019, AJ, 157, 119):
    ``psi_i = (I_i * W_i) * P`` and ``phi_i = W_i * P^2`` with inverse variance
    ``W_i = 1 / V_i`` set to ``0`` on masked, non-finite, or non-positive variance pixels.
    """
    if images.shape != variances.shape or images.ndim != 3:
        raise ValueError("images and variances must both have shape (N, H, W).")

    psf_norm = np.asarray(psf, dtype=float)
    psf_sum = float(np.sum(psf_norm))
    if psf_sum <= 0:
        raise ValueError("PSF kernel sum must be positive.")
    psf_norm = psf_norm / psf_sum
    psf_sq = psf_norm**2

    n_frames, height, width = images.shape
    psi = np.empty((n_frames, height, width), dtype=float)
    phi = np.empty((n_frames, height, width), dtype=float)
    valid = np.isfinite(images) & np.isfinite(variances) & (variances > 0.0)

    psf_flip = psf_norm[::-1, ::-1]
    psf_sq_flip = psf_sq[::-1, ::-1]

    for i in range(n_frames):
        inv_var = np.where(valid[i], 1.0 / np.where(valid[i], variances[i], 1.0), 0.0)
        weighted_img = np.where(valid[i], images[i] * inv_var, 0.0)
        psi[i] = fftconvolve(weighted_img, psf_flip, mode="same")
        phi[i] = np.maximum(fftconvolve(inv_var, psf_sq_flip, mode="same"), 0.0)

    return psi, phi, valid


def _shift_2d_integer_zero(arr: np.ndarray, dy: int, dx: int) -> np.ndarray:
    """Shift a 2D array by integer ``(dy, dx)`` with zero padding."""
    h, w = arr.shape
    out = np.zeros_like(arr)
    y_dst_lo = max(0, dy)
    y_dst_hi = min(h, h + dy)
    x_dst_lo = max(0, dx)
    x_dst_hi = min(w, w + dx)
    if y_dst_lo >= y_dst_hi or x_dst_lo >= x_dst_hi:
        return out
    out[y_dst_lo:y_dst_hi, x_dst_lo:x_dst_hi] = arr[
        y_dst_lo - dy : y_dst_hi - dy, x_dst_lo - dx : x_dst_hi - dx
    ]
    return out


def _bilinear_shift_numpy(arr: np.ndarray, dy: float, dx: float) -> np.ndarray:
    """Fast exact bilinear 2D shift by ``(dy, dx)`` with zero padding."""
    iy = int(np.floor(dy))
    ix = int(np.floor(dx))
    fy = float(dy - iy)
    fx = float(dx - ix)

    w00 = np.float32((1.0 - fy) * (1.0 - fx))
    w01 = np.float32((1.0 - fy) * fx)
    w10 = np.float32(fy * (1.0 - fx))
    w11 = np.float32(fy * fx)

    out = w00 * _shift_2d_integer_zero(arr, iy, ix)
    if w01 != 0.0:
        out += w01 * _shift_2d_integer_zero(arr, iy, ix + 1)
    if w10 != 0.0:
        out += w10 * _shift_2d_integer_zero(arr, iy + 1, ix)
    if w11 != 0.0:
        out += w11 * _shift_2d_integer_zero(arr, iy + 1, ix + 1)
    return out


def _shift_stack_single_velocity_numpy(
    psi: np.ndarray,
    phi: np.ndarray,
    valid: np.ndarray,
    dt_hours: np.ndarray,
    vx_pix_hr: float,
    vy_pix_hr: float,
    min_valid_frames: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Shift and coadd matched-filter maps for one trial velocity (fast float32 NumPy)."""
    n_frames, height, width = psi.shape
    psi_f = np.asarray(psi, dtype=np.float32)
    phi_f = np.asarray(phi, dtype=np.float32)
    valid_u8 = np.asarray(valid, dtype=np.uint8)

    psi_sum = np.zeros((height, width), dtype=np.float32)
    phi_sum = np.zeros((height, width), dtype=np.float32)
    valid_count = np.zeros((height, width), dtype=np.int16)

    # Track the single highest-psi frame per pixel on the fly for O(1) memory leave-one-out
    max_psi = np.full((height, width), -np.inf, dtype=np.float32)
    phi_at_max = np.zeros((height, width), dtype=np.float32)

    for i in range(n_frames):
        # Source at (x0 + vx*dt, y0 + vy*dt) in frame i must be shifted by (-dy, -dx)
        # so it aligns with (x0, y0) in frame 0.
        dx = float(vx_pix_hr * dt_hours[i])
        dy = float(vy_pix_hr * dt_hours[i])
        ps = _bilinear_shift_numpy(psi_f[i], -dy, -dx)
        fs = _bilinear_shift_numpy(phi_f[i], -dy, -dx)
        vs = _shift_2d_integer_zero(valid_u8[i], int(round(-dy)), int(round(-dx)))

        psi_sum += ps
        phi_sum += fs
        valid_count += vs

        better = ps > max_psi
        max_psi = np.where(better, ps, max_psi)
        phi_at_max = np.where(better, fs, phi_at_max)

    good = (phi_sum > 0.0) & (valid_count >= min_valid_frames)
    safe_phi = np.where(good, phi_sum, 1.0)
    snr = np.where(good, psi_sum / np.sqrt(safe_phi), np.nan).astype(float)
    flux = np.where(good, psi_sum / safe_phi, np.nan).astype(float)
    flux_err = np.where(good, 1.0 / np.sqrt(safe_phi), np.nan).astype(float)

    if n_frames > min_valid_frames:
        psi_loo = psi_sum - max_psi
        phi_loo = phi_sum - phi_at_max
        good_loo = (phi_loo > 0.0) & (valid_count - 1 >= min_valid_frames)
        clipped_snr = np.where(
            good_loo, psi_loo / np.sqrt(np.where(good_loo, phi_loo, 1.0)), np.nan
        ).astype(float)
    else:
        clipped_snr = snr.copy()

    return snr, clipped_snr, flux, flux_err, valid_count.astype(int)


def _bilinear_shift_jax(image: "jnp.ndarray", dy: float, dx: float) -> "jnp.ndarray":
    """Bilinear image shift by ``(dy, dx)`` with zero padding in pure JAX."""
    height, width = image.shape
    y = jnp.arange(height, dtype=jnp.float32) - dy
    x = jnp.arange(width, dtype=jnp.float32) - dx

    y0 = jnp.floor(y).astype(jnp.int32)
    x0 = jnp.floor(x).astype(jnp.int32)
    wy = y - y0
    wx = x - x0

    def sample(yi: "jnp.ndarray", xi: "jnp.ndarray") -> "jnp.ndarray":
        in_bounds = (yi[:, None] >= 0) & (yi[:, None] < height) & (xi[None, :] >= 0) & (xi[None, :] < width)
        yc = jnp.clip(yi, 0, height - 1)
        xc = jnp.clip(xi, 0, width - 1)
        vals = image[yc[:, None], xc[None, :]]
        return jnp.where(in_bounds, vals, 0.0)

    v00 = sample(y0, x0)
    v01 = sample(y0, x0 + 1)
    v10 = sample(y0 + 1, x0)
    v11 = sample(y0 + 1, x0 + 1)

    return (
        (1.0 - wy[:, None]) * (1.0 - wx[None, :]) * v00
        + (1.0 - wy[:, None]) * wx[None, :] * v01
        + wy[:, None] * (1.0 - wx[None, :]) * v10
        + wy[:, None] * wx[None, :] * v11
    )


def _shift_stack_single_velocity_jax(
    psi: np.ndarray,
    phi: np.ndarray,
    valid: np.ndarray,
    dt_hours: np.ndarray,
    vx_pix_hr: float,
    vy_pix_hr: float,
    min_valid_frames: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """JAX-accelerated matched-filter shift-and-stack for one trial velocity."""
    if not HAS_JAX:
        raise RuntimeError("JAX is not installed. Install with `uv sync --extra jax`.")

    psi_j = jnp.asarray(psi, dtype=jnp.float32)
    phi_j = jnp.asarray(phi, dtype=jnp.float32)
    valid_j = jnp.asarray(valid, dtype=jnp.float32)
    dt_j = jnp.asarray(dt_hours, dtype=jnp.float32)

    def shift_one(p_i, f_i, v_i, dt_i):
        dx = vx_pix_hr * dt_i
        dy = vy_pix_hr * dt_i
        ps = _bilinear_shift_jax(p_i, -dy, -dx)
        fs = _bilinear_shift_jax(f_i, -dy, -dx)
        vs = _bilinear_shift_jax(v_i, -dy, -dx) > 0.5
        return ps, fs, vs

    psi_frames, phi_frames, valid_frames = jax.vmap(shift_one)(psi_j, phi_j, valid_j, dt_j)
    psi_sum = jnp.sum(psi_frames, axis=0)
    phi_sum = jnp.sum(phi_frames, axis=0)
    valid_count = jnp.sum(valid_frames, axis=0)

    good = (phi_sum > 0.0) & (valid_count >= min_valid_frames)
    safe_phi = jnp.where(good, phi_sum, 1.0)
    snr = jnp.where(good, psi_sum / jnp.sqrt(safe_phi), jnp.nan)
    flux = jnp.where(good, psi_sum / safe_phi, jnp.nan)
    flux_err = jnp.where(good, 1.0 / jnp.sqrt(safe_phi), jnp.nan)

    n_frames = psi.shape[0]
    if n_frames > min_valid_frames:
        max_idx = jnp.argmax(psi_frames, axis=0)
        psi_max = jnp.take_along_axis(psi_frames, max_idx[None, :, :], axis=0)[0]
        phi_max = jnp.take_along_axis(phi_frames, max_idx[None, :, :], axis=0)[0]
        psi_loo = psi_sum - psi_max
        phi_loo = phi_sum - phi_max
        good_loo = (phi_loo > 0.0) & (valid_count - 1 >= min_valid_frames)
        clipped_snr = jnp.where(
            good_loo, psi_loo / jnp.sqrt(jnp.where(good_loo, phi_loo, 1.0)), jnp.nan
        )
    else:
        clipped_snr = snr

    return (
        np.asarray(snr, dtype=float),
        np.asarray(clipped_snr, dtype=float),
        np.asarray(flux, dtype=float),
        np.asarray(flux_err, dtype=float),
        np.asarray(valid_count, dtype=int),
    )


def _compute_epoch_consistency(
    psi: np.ndarray,
    phi: np.ndarray,
    dt_hours: np.ndarray,
    x0_pix: float,
    y0_pix: float,
    vx_pix_hr: float,
    vy_pix_hr: float,
) -> tuple[float, float]:
    """Compute fraction of positive-flux epochs and median per-epoch matched-filter S/N."""
    n_frames, height, width = psi.shape
    epoch_snrs: list[float] = []
    for i in range(n_frames):
        xi = int(round(x0_pix + vx_pix_hr * float(dt_hours[i])))
        yi = int(round(y0_pix + vy_pix_hr * float(dt_hours[i])))
        if 0 <= yi < height and 0 <= xi < width:
            f_val = float(phi[i, yi, xi])
            if f_val > 0.0 and np.isfinite(f_val):
                epoch_snrs.append(float(psi[i, yi, xi]) / np.sqrt(f_val))
    if not epoch_snrs:
        return float("nan"), float("nan")
    arr = np.asarray(epoch_snrs, dtype=float)
    return float(np.mean(arr > 0.0)), float(np.median(arr))


def search_velocity_grid(
    images: np.ndarray,
    variances: np.ndarray,
    times_hours: np.ndarray,
    psf: np.ndarray,
    velocities_pix_hr: np.ndarray,
    snr_threshold: float = 7.0,
    min_clipped_snr: float = 5.5,
    min_pos_epoch_frac: float = 0.65,
    min_median_epoch_snr: float = 0.90,
    min_valid_frames: int | None = None,
    backend: Literal["auto", "jax", "numpy"] = "auto",
    is_null_control: bool = False,
    cluster: bool = True,
    max_peaks_per_velocity: int = 20,
) -> list[ShiftStackCandidate]:
    """Run matched-filter shift-and-stack across a grid of trial velocities."""
    n_frames = images.shape[0]
    dt_hours = np.asarray(times_hours, dtype=float) - float(times_hours[0])
    min_frames = min_valid_frames if min_valid_frames is not None else max(3, int(0.6 * n_frames))

    psi, phi, valid = compute_matched_filter_maps(images, variances, psf)

    use_jax = (backend == "jax") or (backend == "auto" and HAS_JAX)
    worker = _shift_stack_single_velocity_jax if use_jax else _shift_stack_single_velocity_numpy

    candidates: list[ShiftStackCandidate] = []
    for vx, vy in velocities_pix_hr:
        snr_map, clipped_map, flux_map, ferr_map, count_map = worker(
            psi, phi, valid, dt_hours, float(vx), float(vy), min_frames
        )
        if not np.any(np.isfinite(snr_map)):
            continue
        safe_snr = np.where(np.isfinite(snr_map), snr_map, -np.inf)
        local_max = (safe_snr == maximum_filter(safe_snr, size=7)) & (safe_snr >= snr_threshold)
        ys, xs = np.nonzero(local_max)
        if ys.size == 0:
            continue
        order = np.argsort(safe_snr[ys, xs])[::-1][:max_peaks_per_velocity]
        for idx in order:
            y_peak = int(ys[idx])
            x_peak = int(xs[idx])
            peak_snr = float(snr_map[y_peak, x_peak])
            peak_clipped = float(clipped_map[y_peak, x_peak])
            if not (np.isfinite(peak_clipped) and peak_clipped >= min_clipped_snr):
                continue
            pos_frac, med_snr = _compute_epoch_consistency(
                psi, phi, dt_hours, float(x_peak), float(y_peak), float(vx), float(vy)
            )
            if not (
                np.isfinite(pos_frac)
                and np.isfinite(med_snr)
                and pos_frac >= min_pos_epoch_frac
                and med_snr >= min_median_epoch_snr
            ):
                continue
            candidates.append(
                ShiftStackCandidate(
                    x0_pix=float(x_peak),
                    y0_pix=float(y_peak),
                    vx_pix_per_hr=float(vx),
                    vy_pix_per_hr=float(vy),
                    snr=peak_snr,
                    clipped_snr=peak_clipped,
                    flux=float(flux_map[y_peak, x_peak]),
                    flux_err=float(ferr_map[y_peak, x_peak]),
                    n_valid_frames=int(count_map[y_peak, x_peak]),
                    is_null_control=is_null_control,
                    pos_epoch_frac=pos_frac,
                    median_epoch_snr=med_snr,
                )
            )

    candidates.sort(key=lambda c: c.snr, reverse=True)
    if cluster:
        return cluster_candidates_4d(candidates)
    return candidates


def extract_shifted_cutouts(
    images: np.ndarray,
    times_hours: np.ndarray,
    x0_pix: float,
    y0_pix: float,
    vx_pix_per_hr: float,
    vy_pix_per_hr: float,
    stamp_size: int = 21,
) -> dict[str, np.ndarray]:
    """Extract mean, median, and sigma-clipped coadd stamps along a trajectory."""
    if stamp_size % 2 == 0 or stamp_size < 5:
        raise ValueError("stamp_size must be an odd integer >= 5.")

    n_frames, height, width = images.shape
    half = stamp_size // 2
    dt_hours = np.asarray(times_hours, dtype=float) - float(times_hours[0])
    stamps = np.full((n_frames, stamp_size, stamp_size), np.nan, dtype=float)

    for i in range(n_frames):
        cx = x0_pix + vx_pix_per_hr * dt_hours[i]
        cy = y0_pix + vy_pix_per_hr * dt_hours[i]
        ix = int(np.round(cx))
        iy = int(np.round(cy))
        sub_dx = cx - ix
        sub_dy = cy - iy

        # Extract slightly padded patch for sub-pixel alignment
        pad = 2
        y_lo, y_hi = iy - half - pad, iy + half + pad + 1
        x_lo, x_hi = ix - half - pad, ix + half + pad + 1
        if y_lo < 0 or x_lo < 0 or y_hi > height or x_hi > width:
            continue
        patch = images[i, y_lo:y_hi, x_lo:x_hi]
        if not np.all(np.isfinite(patch)):
            patch = np.where(np.isfinite(patch), patch, np.nanmedian(patch))
        aligned = ndimage_shift(patch, shift=(-sub_dy, -sub_dx), order=1, mode="nearest")
        stamps[i] = aligned[pad : pad + stamp_size, pad : pad + stamp_size]

    mean_stamp = np.nanmean(stamps, axis=0)
    median_stamp = np.nanmedian(stamps, axis=0)

    # 3-sigma clipped mean per pixel across epochs
    med_3d = np.nanmedian(stamps, axis=0, keepdims=True)
    mad = 1.4826 * np.nanmedian(np.abs(stamps - med_3d), axis=0, keepdims=True)
    mad = np.where(mad > 0, mad, np.nan)
    keep = np.abs(stamps - med_3d) <= 3.0 * mad
    clipped = np.where(keep | ~np.isfinite(mad), stamps, np.nan)
    clipped_stamp = np.nanmean(clipped, axis=0)

    # Central 3x3 aperture light curve
    c = half
    lc = np.nansum(stamps[:, c - 1 : c + 2, c - 1 : c + 2], axis=(1, 2))

    return {
        "mean": mean_stamp,
        "median": median_stamp,
        "clipped": clipped_stamp,
        "light_curve": lc,
    }


def inject_synthetic_kbo(
    images: np.ndarray,
    times_hours: np.ndarray,
    psf: np.ndarray,
    x0_pix: float,
    y0_pix: float,
    vx_pix_per_hr: float,
    vy_pix_per_hr: float,
    flux_per_frame: float,
) -> np.ndarray:
    """Inject a synthetic PSF-convolved moving point source into an image cube."""
    out = np.array(images, dtype=float, copy=True)
    n_frames, height, width = out.shape
    dt_hours = np.asarray(times_hours, dtype=float) - float(times_hours[0])
    psf_norm = psf / np.sum(psf)
    ph, pw = psf_norm.shape
    hy, hx = ph // 2, pw // 2

    for i in range(n_frames):
        cx = x0_pix + vx_pix_per_hr * dt_hours[i]
        cy = y0_pix + vy_pix_per_hr * dt_hours[i]
        ix = int(np.round(cx))
        iy = int(np.round(cy))
        frac_x = cx - ix
        frac_y = cy - iy

        shifted_psf = ndimage_shift(
            psf_norm, shift=(frac_y, frac_x), order=3, mode="constant", cval=0.0
        )
        y_lo, y_hi = iy - hy, iy + hy + 1
        x_lo, x_hi = ix - hx, ix + hx + 1
        if y_lo >= 0 and x_lo >= 0 and y_hi <= height and x_hi <= width:
            out[i, y_lo:y_hi, x_lo:x_hi] += flux_per_frame * shifted_psf

    return out


def subpixel_peak_offset(patch: np.ndarray, iy: int, ix: int) -> tuple[float, float]:
    """Estimate sub-pixel peak offset ``(dy, dx)`` around integer pixel ``(iy, ix)`` via 1D parabolic fits.

    Returns ``(0.0, 0.0)`` if the neighbor pixels are out of bounds, non-finite, or non-concave.
    Each axis offset is clamped to ``[-0.5, 0.5]`` pixels.
    """
    h, w = patch.shape
    dy, dx = 0.0, 0.0
    if 1 <= iy < h - 1:
        ym, y0, yp = float(patch[iy - 1, ix]), float(patch[iy, ix]), float(patch[iy + 1, ix])
        if np.isfinite(ym) and np.isfinite(y0) and np.isfinite(yp):
            denom_y = 2.0 * (ym - 2.0 * y0 + yp)
            if denom_y < -1e-12:
                dy = float(np.clip((ym - yp) / denom_y, -0.5, 0.5))
    if 1 <= ix < w - 1:
        xm, x0, xp = float(patch[iy, ix - 1]), float(patch[iy, ix]), float(patch[iy, ix + 1])
        if np.isfinite(xm) and np.isfinite(x0) and np.isfinite(xp):
            denom_x = 2.0 * (xm - 2.0 * x0 + xp)
            if denom_x < -1e-12:
                dx = float(np.clip((xm - xp) / denom_x, -0.5, 0.5))
    return dy, dx

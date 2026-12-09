"""Matched-filter shift-and-stack engine (JAX + NumPy fallback) for faint KBOs."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Literal

import astropy.constants as const
import astropy.units as u
import numpy as np
from scipy.ndimage import correlate, shift as ndimage_shift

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

    for i in range(n_frames):
        inv_var = np.where(valid[i], 1.0 / np.where(valid[i], variances[i], 1.0), 0.0)
        weighted_img = np.where(valid[i], images[i] * inv_var, 0.0)
        psi[i] = correlate(weighted_img, psf_norm, mode="constant", cval=0.0)
        phi[i] = correlate(inv_var, psf_sq, mode="constant", cval=0.0)

    return psi, phi, valid


def _shift_stack_single_velocity_numpy(
    psi: np.ndarray,
    phi: np.ndarray,
    valid: np.ndarray,
    dt_hours: np.ndarray,
    vx_pix_hr: float,
    vy_pix_hr: float,
    min_valid_frames: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Shift and coadd matched-filter maps for one trial velocity (NumPy/SciPy)."""
    n_frames, height, width = psi.shape
    psi_frames = np.empty((n_frames, height, width), dtype=float)
    phi_frames = np.empty((n_frames, height, width), dtype=float)
    valid_count = np.zeros((height, width), dtype=int)

    for i in range(n_frames):
        # Source at (x0 + vx*dt, y0 + vy*dt) in frame i must be shifted by (-dy, -dx)
        # so it aligns with (x0, y0) in frame 0.
        dx = float(vx_pix_hr * dt_hours[i])
        dy = float(vy_pix_hr * dt_hours[i])
        psi_frames[i] = ndimage_shift(
            psi[i], shift=(-dy, -dx), order=1, mode="constant", cval=0.0
        )
        phi_frames[i] = ndimage_shift(
            phi[i], shift=(-dy, -dx), order=1, mode="constant", cval=0.0
        )
        shifted_valid = ndimage_shift(
            valid[i].astype(float), shift=(-dy, -dx), order=0, mode="constant", cval=0.0
        )
        valid_count += shifted_valid > 0.5

    psi_sum = np.sum(psi_frames, axis=0)
    phi_sum = np.sum(phi_frames, axis=0)

    good = (phi_sum > 0.0) & (valid_count >= min_valid_frames)
    snr = np.where(good, psi_sum / np.sqrt(np.where(good, phi_sum, 1.0)), np.nan)
    flux = np.where(good, psi_sum / np.where(good, phi_sum, 1.0), np.nan)
    flux_err = np.where(good, 1.0 / np.sqrt(np.where(good, phi_sum, 1.0)), np.nan)

    # Leave-one-out (drop max-psi frame) S/N to reject single-frame cosmic-ray spikes.
    if n_frames > min_valid_frames:
        max_idx = np.argmax(psi_frames, axis=0)
        yy, xx = np.ogrid[:height, :width]
        psi_loo = psi_sum - psi_frames[max_idx, yy, xx]
        phi_loo = phi_sum - phi_frames[max_idx, yy, xx]
        good_loo = (phi_loo > 0.0) & (valid_count - 1 >= min_valid_frames)
        clipped_snr = np.where(
            good_loo, psi_loo / np.sqrt(np.where(good_loo, phi_loo, 1.0)), np.nan
        )
    else:
        clipped_snr = snr.copy()

    return snr, clipped_snr, flux, flux_err, valid_count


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


def search_velocity_grid(
    images: np.ndarray,
    variances: np.ndarray,
    times_hours: np.ndarray,
    psf: np.ndarray,
    velocities_pix_hr: np.ndarray,
    snr_threshold: float = 7.0,
    min_clipped_snr: float = 5.5,
    min_valid_frames: int | None = None,
    backend: Literal["auto", "jax", "numpy"] = "auto",
    is_null_control: bool = False,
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
        peak_flat = int(np.nanargmax(snr_map))
        y_peak, x_peak = np.unravel_index(peak_flat, snr_map.shape)
        peak_snr = float(snr_map[y_peak, x_peak])
        peak_clipped = float(clipped_map[y_peak, x_peak])
        if peak_snr >= snr_threshold and np.isfinite(peak_clipped) and peak_clipped >= min_clipped_snr:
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
                )
            )

    candidates.sort(key=lambda c: c.snr, reverse=True)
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

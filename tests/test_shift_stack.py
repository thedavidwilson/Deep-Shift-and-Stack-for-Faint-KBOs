"""Offline regression tests for the matched-filter shift-and-stack engine."""

from __future__ import annotations

import numpy as np
import pytest

from src.shift_stack import (
    ShiftStackCandidate,
    _shift_stack_single_velocity_numpy,
    build_ecliptic_wcs_velocity_grid,
    build_velocity_grid,
    cluster_candidates_4d,
    compute_matched_filter_maps,
    extract_shifted_cutouts,
    gaussian_psf,
    inject_synthetic_kbo,
    opposition_angular_rate_arcsec_per_hr,
    search_velocity_grid,
)


def test_opposition_angular_rate_physical_values() -> None:
    rate_45 = float(opposition_angular_rate_arcsec_per_hr(45.0))
    rate_30 = float(opposition_angular_rate_arcsec_per_hr(30.0))
    rate_mba = float(opposition_angular_rate_arcsec_per_hr(2.5))

    assert 2.75 < rate_45 < 3.05
    assert 4.00 < rate_30 < 4.35
    assert 34.0 < rate_mba < 38.5

    with pytest.raises(ValueError):
        opposition_angular_rate_arcsec_per_hr(1.0)


def test_null_control_rotates_velocity_cone_180_deg() -> None:
    sci = build_velocity_grid(pixel_scale_arcsec=0.263, null_control=False)
    null = build_velocity_grid(pixel_scale_arcsec=0.263, null_control=True)
    assert sci.shape == null.shape
    np.testing.assert_allclose(np.mean(sci, axis=0), -np.mean(null, axis=0), atol=1e-10)


def test_injection_recovery_and_null_control() -> None:
    rng = np.random.default_rng(123)
    n_frames, height, width = 20, 64, 64
    times_hours = np.linspace(0.0, 2.0, n_frames)
    psf = gaussian_psf(fwhm_pix=3.0, size=11)

    sigma_bg = 1.0
    images = rng.normal(0.0, sigma_bg, size=(n_frames, height, width))
    variances = np.full_like(images, sigma_bg**2)

    psf_norm = float(np.sqrt(np.sum(psf**2)))
    flux_per_frame = 2.0 * sigma_bg / psf_norm  # single-frame S/N ~ 2.0
    images = inject_synthetic_kbo(
        images, times_hours, psf, x0_pix=40.0, y0_pix=32.0, vx_pix_per_hr=-5.0, vy_pix_per_hr=0.0, flux_per_frame=flux_per_frame
    )

    vel_grid = np.array([[-5.0, 0.0], [-4.5, 0.0], [-5.5, 0.0]])
    null_grid = -vel_grid

    sci = search_velocity_grid(
        images, variances, times_hours, psf, vel_grid, snr_threshold=7.0, min_clipped_snr=5.5, backend="numpy"
    )
    null = search_velocity_grid(
        images, variances, times_hours, psf, null_grid, snr_threshold=7.0, min_clipped_snr=5.5, backend="numpy", is_null_control=True
    )

    assert len(sci) >= 1
    best = sci[0]
    assert best.snr > 7.5
    assert best.clipped_snr > 6.5
    assert abs(best.x0_pix - 40.0) <= 1.0
    assert abs(best.y0_pix - 32.0) <= 1.0
    assert len(null) == 0


def test_cosmic_ray_rejected_by_leave_one_out() -> None:
    rng = np.random.default_rng(7)
    n_frames, height, width = 20, 48, 48
    times_hours = np.linspace(0.0, 2.0, n_frames)
    psf = gaussian_psf(fwhm_pix=3.0, size=11)

    images = rng.normal(0.0, 1.0, size=(n_frames, height, width))
    variances = np.ones_like(images)

    # Inject a bright single-frame cosmic ray (50 sigma in 1 frame only)
    images[5, 24, 24] += 50.0

    vel_grid = np.array([[0.0, 0.0]])
    cands = search_velocity_grid(
        images, variances, times_hours, psf, vel_grid, snr_threshold=7.0, min_clipped_snr=5.5, backend="numpy"
    )
    assert len(cands) == 0


def test_half_night_dipole_rejected_by_epoch_consistency() -> None:
    rng = np.random.default_rng(19)
    n_frames, height, width = 20, 48, 48
    times_hours = np.linspace(0.0, 1.0, n_frames)
    psf = gaussian_psf(fwhm_pix=3.0, size=11)

    images = rng.normal(0.0, 1.0, size=(n_frames, height, width))
    variances = np.ones_like(images)

    # Inject a bright source ONLY in frames 0..6 (35% of epochs), mimicking a seeing dipole
    half_only = inject_synthetic_kbo(
        images[:7], times_hours[:7], psf, x0_pix=24.0, y0_pix=24.0, vx_pix_per_hr=0.0, vy_pix_per_hr=0.0, flux_per_frame=35.0
    )
    images[:7] = half_only

    vel_grid = np.array([[0.0, 0.0]])
    cands = search_velocity_grid(
        images,
        variances,
        times_hours,
        psf,
        vel_grid,
        snr_threshold=7.0,
        min_clipped_snr=5.5,
        min_pos_epoch_frac=0.65,
        min_median_epoch_snr=0.90,
        backend="numpy",
    )
    assert len(cands) == 0


def test_masked_pixels_produce_nan_not_zero() -> None:
    n_frames, height, width = 10, 24, 24
    images = np.full((n_frames, height, width), np.nan)
    variances = np.ones_like(images)
    psf = gaussian_psf(fwhm_pix=2.5, size=7)
    dt_hours = np.linspace(0.0, 1.0, n_frames)

    psi, phi, valid = compute_matched_filter_maps(images, variances, psf)
    snr, clipped, flux, ferr, counts = _shift_stack_single_velocity_numpy(
        psi, phi, valid, dt_hours, vx_pix_hr=0.0, vy_pix_hr=0.0, min_valid_frames=5
    )
    assert np.all(np.isnan(snr))
    assert np.all(np.isnan(clipped))
    assert np.all(np.isnan(flux))
    assert np.all(np.isnan(ferr))
    assert np.all(counts == 0)


def test_extract_shifted_cutouts_recovers_central_peak() -> None:
    n_frames, height, width = 15, 64, 64
    times_hours = np.linspace(0.0, 1.5, n_frames)
    psf = gaussian_psf(fwhm_pix=3.0, size=11)
    images = np.zeros((n_frames, height, width))
    images = inject_synthetic_kbo(
        images, times_hours, psf, x0_pix=36.0, y0_pix=30.0, vx_pix_per_hr=-4.0, vy_pix_per_hr=1.0, flux_per_frame=100.0
    )

    cutouts = extract_shifted_cutouts(
        images, times_hours, x0_pix=36.0, y0_pix=30.0, vx_pix_per_hr=-4.0, vy_pix_per_hr=1.0, stamp_size=15
    )
    center = 7
    assert cutouts["mean"].shape == (15, 15)
    assert cutouts["median"].shape == (15, 15)
    assert cutouts["clipped"].shape == (15, 15)
    assert cutouts["light_curve"].shape == (n_frames,)
    assert np.unravel_index(int(np.nanargmax(cutouts["median"])), (15, 15)) == (center, center)


def test_cluster_candidates_4d_collapses_adjacent_peaks() -> None:
    c1 = ShiftStackCandidate(38.0, 32.0, -5.0, 0.0, 9.0, 8.3, 9.0, 1.0, 20)
    c2 = ShiftStackCandidate(37.0, 33.0, -4.9, -0.8, 8.7, 8.1, 8.7, 1.0, 20)
    c3 = ShiftStackCandidate(100.0, 120.0, -5.0, 0.0, 7.8, 7.2, 7.8, 1.0, 20)
    clustered = cluster_candidates_4d([c2, c3, c1], pos_tol_pix=6.0, vel_tol_pix_hr=4.0)
    assert len(clustered) == 2
    assert clustered[0].snr == 9.0
    assert clustered[1].x0_pix == 100.0


def test_build_ecliptic_wcs_velocity_grid_rotates_null_control() -> None:
    from astropy.wcs import WCS

    w = WCS(naxis=2)
    w.wcs.crpix = [500.0, 500.0]
    w.wcs.crval = [219.0, -12.8]
    w.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    # 90-degree rotated DECam-like CD matrix
    w.wcs.cd = [[0.0, 7.3e-5], [-7.3e-5, 0.0]]

    sci = build_ecliptic_wcs_velocity_grid(w, (1000, 1000), null_control=False)
    null = build_ecliptic_wcs_velocity_grid(w, (1000, 1000), null_control=True)
    assert sci.shape == null.shape
    np.testing.assert_allclose(np.mean(sci, axis=0), -np.mean(null, axis=0), rtol=1e-2, atol=1e-2)


def test_subpixel_peak_offset_recovers_fractional_shift() -> None:
    from src.shift_stack import subpixel_peak_offset

    yy, xx = np.mgrid[0:15, 0:15]
    img = np.exp(-0.5 * (((xx - 7.3) ** 2 + (yy - 6.75) ** 2) / 1.5**2))
    iy, ix = np.unravel_index(int(np.argmax(img)), img.shape)
    dy, dx = subpixel_peak_offset(img, iy, ix)
    assert abs((iy + dy) - 6.75) < 0.08
    assert abs((ix + dx) - 7.3) < 0.08


def test_jwst_l2_apparent_rate_quadrature_and_opposition() -> None:
    from src.shift_stack import jwst_l2_apparent_rate_arcsec_per_hr

    # At quadrature (90 deg), L2 reflex vanishes -> purely prograde (~ -0.6"/hr at 40 AU)
    r_quad = float(jwst_l2_apparent_rate_arcsec_per_hr(40.0, solar_elongation_deg=90.0))
    assert -1.0 < r_quad < -0.3
    # At 130 deg elongation, retrograde reflex dominates (~ +1.5 to +2.5"/hr at 40 AU)
    r_130 = float(jwst_l2_apparent_rate_arcsec_per_hr(40.0, solar_elongation_deg=130.0))
    assert 1.2 < r_130 < 2.6

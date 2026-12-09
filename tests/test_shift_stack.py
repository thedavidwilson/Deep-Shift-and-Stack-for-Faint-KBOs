"""Offline regression tests for the matched-filter shift-and-stack engine."""

from __future__ import annotations

import numpy as np
import pytest

from src.shift_stack import (
    _shift_stack_single_velocity_numpy,
    build_velocity_grid,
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

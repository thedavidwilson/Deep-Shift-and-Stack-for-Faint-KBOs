"""Offline regression tests for split-half static-sky template subtraction."""

from __future__ import annotations

import numpy as np

from src.preprocess import subtract_static_template
from src.shift_stack import gaussian_psf, inject_synthetic_kbo, search_velocity_grid


def test_split_half_prevents_slow_kbo_self_subtraction() -> None:
    """Verify split-half subtraction recovers more flux than full-median for a slow KBO."""
    rng = np.random.default_rng(77)
    n_frames, height, width = 20, 64, 64
    times_hours = np.linspace(0.0, 0.79, n_frames)
    psf = gaussian_psf(fwhm_pix=3.3, size=11)

    images = rng.normal(0.0, 1.0, size=(n_frames, height, width))
    variances = np.ones_like(images)

    # Inject a slow KBO moving 6.0 pix/hr (~1.6"/hr -> only 4.7 px total over 0.79 hr)
    psf_norm = float(np.sqrt(np.sum(psf**2)))
    flux_per_frame = 2.5 * 1.0 / psf_norm
    images = inject_synthetic_kbo(
        images, times_hours, psf, x0_pix=36.0, y0_pix=32.0, vx_pix_per_hr=-6.0, vy_pix_per_hr=0.0, flux_per_frame=flux_per_frame
    )

    diff_split, var_split = subtract_static_template(
        images, variances, bright_star_sigma=10.0, star_dilate_pix=0, temporal_std_sigma=10.0, template_mode="split_half"
    )
    diff_full, var_full = subtract_static_template(
        images, variances, bright_star_sigma=10.0, star_dilate_pix=0, temporal_std_sigma=10.0, template_mode="full_median"
    )

    vel = np.array([[-6.0, 0.0]])
    c_split = search_velocity_grid(diff_split, var_split, times_hours, psf, vel, snr_threshold=5.0, min_clipped_snr=4.0, backend="numpy")
    c_full = search_velocity_grid(diff_full, var_full, times_hours, psf, vel, snr_threshold=5.0, min_clipped_snr=4.0, backend="numpy")

    assert len(c_split) == 1
    assert c_split[0].snr >= 7.0
    assert c_split[0].flux > 0.75 * flux_per_frame
    if c_full:
        assert c_split[0].flux > c_full[0].flux

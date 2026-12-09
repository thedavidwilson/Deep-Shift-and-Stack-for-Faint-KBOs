"""Command-line entry point for the deep KBO shift-and-stack pipeline."""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from src.shift_stack import (
    build_velocity_grid,
    gaussian_psf,
    inject_synthetic_kbo,
    search_velocity_grid,
)


def run_synthetic_injection_demo(
    out_path: Path | None = None,
    seed: int = 42,
) -> pd.DataFrame:
    """Run an offline synthetic injection-recovery test (20 frames, single-frame S/N ~ 2)."""
    rng = np.random.default_rng(seed)
    n_frames, height, width = 20, 64, 64
    times_hours = np.linspace(0.0, 2.0, n_frames)
    psf = gaussian_psf(fwhm_pix=3.0, size=11)

    sigma_bg = 1.0
    images = rng.normal(0.0, sigma_bg, size=(n_frames, height, width))
    variances = np.full_like(images, sigma_bg**2)

    # Choose flux so single-frame matched-filter S/N is ~2.0 (stacked S/N ~ 2 * sqrt(20) ~ 8.9)
    single_frame_snr_target = 2.0
    psf_norm_factor = float(np.sqrt(np.sum(psf**2)))
    flux_per_frame = single_frame_snr_target * sigma_bg / psf_norm_factor

    true_x0, true_y0 = 38.0, 32.0
    true_vx, true_vy = -5.0, 0.0  # pixels/hr (~1.3 arcsec/hr at 0.263"/pix DECam scale)
    images = inject_synthetic_kbo(
        images=images,
        times_hours=times_hours,
        psf=psf,
        x0_pix=true_x0,
        y0_pix=true_y0,
        vx_pix_per_hr=true_vx,
        vy_pix_per_hr=true_vy,
        flux_per_frame=flux_per_frame,
    )

    vel_grid = build_velocity_grid(
        pixel_scale_arcsec=0.263,
        min_rate_arcsec_hr=1.0,
        max_rate_arcsec_hr=2.0,
        rate_step_arcsec_hr=0.315,
        ecliptic_pa_deg=180.0,
        half_angle_deg=10.0,
        angle_step_deg=10.0,
        null_control=False,
    )
    null_grid = build_velocity_grid(
        pixel_scale_arcsec=0.263,
        min_rate_arcsec_hr=1.0,
        max_rate_arcsec_hr=2.0,
        rate_step_arcsec_hr=0.315,
        ecliptic_pa_deg=180.0,
        half_angle_deg=10.0,
        angle_step_deg=10.0,
        null_control=True,
    )

    science_cands = search_velocity_grid(
        images, variances, times_hours, psf, vel_grid, snr_threshold=7.0, is_null_control=False
    )
    null_cands = search_velocity_grid(
        images, variances, times_hours, psf, null_grid, snr_threshold=7.0, is_null_control=True
    )

    rows = [c.__dict__ for c in (science_cands + null_cands)]
    df = pd.DataFrame(rows)
    if out_path is not None:
        out_path.parent.mkdir(parents=True, exist_ok=True)
        df.to_csv(out_path, index=False)
    return df


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Deep shift-and-stack search for faint KBOs in DECam/JWST fields."
    )
    parser.add_argument(
        "--demo",
        action="store_true",
        help="Run an offline synthetic KBO injection-recovery benchmark.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=None,
        help="Optional output CSV path for candidate table.",
    )
    args = parser.parse_args()

    if args.demo:
        df = run_synthetic_injection_demo(out_path=args.out)
        print(f"Synthetic injection-recovery complete: {len(df)} threshold-crossing grid peaks.")
        if not df.empty:
            print(df.head(5).to_string(index=False))
    else:
        print(
            "No FITS exposure directory supplied. Pass --demo to run the offline "
            "synthetic injection-recovery benchmark, or use src.archive_query to "
            "retrieve public DECam/JWST sequences first."
        )


if __name__ == "__main__":
    main()

"""Command-line entry point for the deep KBO shift-and-stack pipeline."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from src.model_router import ModelRouter
from src.preprocess import load_and_align_sequence
from src.shift_stack import (
    build_ecliptic_wcs_velocity_grid,
    build_velocity_grid,
    extract_shifted_cutouts,
    gaussian_psf,
    inject_synthetic_kbo,
    search_velocity_grid,
)
from src.vetting import (
    embed_cutout_stamp,
    render_candidate_stamp_png,
    vet_candidate,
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

    single_frame_snr_target = 2.0
    psf_norm_factor = float(np.sqrt(np.sum(psf**2)))
    flux_per_frame = single_frame_snr_target * sigma_bg / psf_norm_factor

    true_x0, true_y0 = 38.0, 32.0
    true_vx, true_vy = -5.0, 0.0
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


def _run_real_sky_injection_check(
    cube_images: np.ndarray,
    cube_variances: np.ndarray,
    times_hours: np.ndarray,
    psf: np.ndarray,
    sci_grid: np.ndarray,
    magzero: float,
    cutout_dir: Path,
) -> list[dict[str, Any]]:
    """Inject 4 synthetic KBOs across VR=23.5..25.0 into real DECam frames to verify recovery."""
    # Pick the middle velocity of the retrograde KBO science grid
    vx_inj, vy_inj = sci_grid[len(sci_grid) // 2]
    h, w = cube_images.shape[1:]
    # Choose clean unmasked coordinates near the interior
    rng = np.random.default_rng(2026)
    valid_map = np.mean(np.isfinite(cube_images), axis=0) > 0.9
    ys_ok, xs_ok = np.nonzero(valid_map[150 : h - 150, 150 : w - 150])
    ys_ok = ys_ok + 150
    xs_ok = xs_ok + 150

    # Compute empirical 1-sigma single-frame PSF flux noise from the real variance cube
    med_var = float(np.nanmedian(cube_variances))
    psf_norm = float(np.sqrt(np.sum(psf**2)))
    sigma_flux_1 = float(np.sqrt(med_var) / psf_norm)

    target_snrs_per_frame = [1.5, 2.0, 2.5, 3.0]
    injected_cube = cube_images.copy()
    truths: list[tuple[float, float, float, float]] = []
    for snr1 in target_snrs_per_frame:
        pick = int(rng.integers(0, len(xs_ok)))
        x0, y0 = float(xs_ok[pick]), float(ys_ok[pick])
        flux_frame = snr1 * sigma_flux_1
        mag_eq = float(magzero - 2.5 * np.log10(flux_frame)) if np.isfinite(magzero) and flux_frame > 0 else float("nan")
        injected_cube = inject_synthetic_kbo(
            injected_cube,
            times_hours,
            psf,
            x0_pix=x0,
            y0_pix=y0,
            vx_pix_per_hr=float(vx_inj),
            vy_pix_per_hr=float(vy_inj),
            flux_per_frame=flux_frame,
        )
        truths.append((snr1, mag_eq, x0, y0))

    # Search only the injected velocity to check sensitivity directly
    recovered = search_velocity_grid(
        injected_cube,
        cube_variances,
        times_hours,
        psf,
        np.array([[vx_inj, vy_inj]]),
        snr_threshold=7.0,
        min_clipped_snr=5.5,
        is_null_control=False,
    )

    results: list[dict[str, Any]] = []
    proto_dir = cutout_dir / "real_prototypes"
    proto_dir.mkdir(parents=True, exist_ok=True)
    for idx, (snr1, mag, x0, y0) in enumerate(truths):
        match = None
        for c in recovered:
            if np.hypot(c.x0_pix - x0, c.y0_pix - y0) <= 6.0:
                match = c
                break
        stamps = extract_shifted_cutouts(
            injected_cube, times_hours, x0, y0, float(vx_inj), float(vy_inj), stamp_size=25
        )
        png = render_candidate_stamp_png(
            stamps["mean"],
            stamps["median"],
            stamps["clipped"],
            stamps["light_curve"],
            title=f"Injected KBO SNR1={snr1:.1f} (VR~{mag:.1f}) | rec={'YES' if match else 'NO'}",
        )
        proto_path = proto_dir / f"synth_kbo_{idx:02d}_snr{snr1:.1f}.png"
        proto_path.write_bytes(png)
        results.append(
            {
                "target_single_frame_snr": snr1,
                "injected_mag_vr": mag,
                "x0_pix": x0,
                "y0_pix": y0,
                "recovered": match is not None,
                "recovered_snr": float(match.snr) if match else float("nan"),
                "recovered_clipped_snr": float(match.clipped_snr) if match else float("nan"),
                "proto_path": str(proto_path),
            }
        )
    return results


def run_pilot_search(
    manifest_path: Path,
    out_csv: Path = Path("data/pilot_candidates.csv"),
    cutout_dir: Path = Path("figures/pilot_cutouts"),
    crop_box: tuple[int, int, int, int] | None = (500, 3500, 250, 1750),
    snr_threshold: float = 7.0,
    min_clipped_snr: float = 5.5,
    max_cutouts: int = 20,
    run_vetting: bool = False,
    mode: str = "kbo",
) -> pd.DataFrame:
    """Run WCS-aligned shift-and-stack on a downloaded DECam pilot manifest."""
    cube = load_and_align_sequence(manifest_path, crop_box=crop_box)
    # For fast-moving MBAs, cap baseline to 15 frames (~0.6 hr) so velocity-grid
    # spacing stays sub-FWHM and objects do not cross off the CCD edge.
    images = cube.images
    variances = cube.variances
    times_hours = cube.times_hours
    if mode == "mba" and images.shape[0] > 15:
        images = images[:15]
        variances = variances[:15]
        times_hours = times_hours[:15]

    valid_frac = float(np.mean(np.isfinite(images)))
    print(
        f"Aligned {images.shape[0]} frames (mode={mode}, dropped {len(cube.dropped_stems)}: {cube.dropped_stems}), "
        f"shape={images.shape}, unmasked={valid_frac:.3f}, span={times_hours[-1]:.2f} hr, "
        f"FWHM={cube.fwhm_pix:.2f} px, MAGZERO={cube.magzero:.2f}",
        flush=True,
    )

    psf_size = int(max(11, 2 * round(cube.fwhm_pix * 1.5) + 1))
    psf = gaussian_psf(fwhm_pix=cube.fwhm_pix, size=psf_size)

    if mode == "mba":
        grid_kwargs = dict(
            min_rate_arcsec_hr=24.0,
            max_rate_arcsec_hr=46.0,
            rate_step_arcsec_hr=2.0,
            half_angle_deg=12.0,
            angle_step_deg=4.0,
        )
    else:
        grid_kwargs = dict(
            min_rate_arcsec_hr=1.5,
            max_rate_arcsec_hr=5.0,
            rate_step_arcsec_hr=0.7,
            half_angle_deg=15.0,
            angle_step_deg=15.0,
        )

    sci_grid = build_ecliptic_wcs_velocity_grid(
        cube.ref_wcs, images.shape[1:], null_control=False, **grid_kwargs
    )
    null_grid = build_ecliptic_wcs_velocity_grid(
        cube.ref_wcs, images.shape[1:], null_control=True, **grid_kwargs
    )

    # Real-sky synthetic injection-recovery check
    inj_results = _run_real_sky_injection_check(
        images, variances, times_hours, psf, sci_grid, cube.magzero, cutout_dir
    )
    inj_df = pd.DataFrame(inj_results)
    inj_df.to_csv(out_csv.with_name(f"{out_csv.stem}_injection_recovery.csv"), index=False)
    print(
        f"Real-sky injection recovery: {int(inj_df['recovered'].sum())}/{len(inj_df)} recovered "
        f"(VR={[round(x, 2) for x in inj_df['injected_mag_vr']]}, S/N={[round(x, 1) if np.isfinite(x) else None for x in inj_df['recovered_snr']]})",
        flush=True,
    )

    print(
        f"Searching {len(sci_grid)} science velocities + {len(null_grid)} null-control velocities...",
        flush=True,
    )

    sci_cands = search_velocity_grid(
        images,
        variances,
        times_hours,
        psf,
        sci_grid,
        snr_threshold=snr_threshold,
        min_clipped_snr=min_clipped_snr,
        is_null_control=False,
    )
    null_cands = search_velocity_grid(
        images,
        variances,
        times_hours,
        psf,
        null_grid,
        snr_threshold=snr_threshold,
        min_clipped_snr=min_clipped_snr,
        is_null_control=True,
    )

    all_cands = sci_cands + null_cands
    rows: list[dict[str, object]] = []
    cutout_dir.mkdir(parents=True, exist_ok=True)

    for idx, c in enumerate(all_cands):
        sky = cube.ref_wcs.pixel_to_world(c.x0_pix, c.y0_pix)
        est_mag = (
            float(cube.magzero - 2.5 * np.log10(c.flux))
            if np.isfinite(cube.magzero) and c.flux > 0
            else float("nan")
        )
        cid = f"{'null' if c.is_null_control else 'sci'}_{idx:04d}"
        stamp_path = ""
        if idx < max_cutouts:
            stamps = extract_shifted_cutouts(
                images,
                times_hours,
                c.x0_pix,
                c.y0_pix,
                c.vx_pix_per_hr,
                c.vy_pix_per_hr,
                stamp_size=25,
            )
            png = render_candidate_stamp_png(
                stamps["mean"],
                stamps["median"],
                stamps["clipped"],
                stamps["light_curve"],
                title=f"{cid} | S/N={c.snr:.1f} (clip={c.clipped_snr:.1f}, pos={c.pos_epoch_frac:.0%}) | VR~{est_mag:.2f}",
            )
            p = cutout_dir / f"{cid}.png"
            p.write_bytes(png)
            stamp_path = str(p)

        rows.append(
            {
                "candidate_id": cid,
                "ra_deg": float(sky.ra.deg),
                "dec_deg": float(sky.dec.deg),
                "est_mag_vr": est_mag,
                "stamp_path": stamp_path,
                **c.__dict__,
            }
        )

    df = pd.DataFrame(rows)
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out_csv, index=False)
    print(
        f"Pilot search complete: {len(sci_cands)} clustered science candidates, "
        f"{len(null_cands)} clustered null-control candidates -> {out_csv}",
        flush=True,
    )

    if run_vetting and not df.empty:
        vet_pilot_candidates(df, inj_df, out_csv.with_name("pilot_vetted.csv"))

    return df


def vet_pilot_candidates(
    cand_df: pd.DataFrame,
    inj_df: pd.DataFrame,
    out_vet_csv: Path,
    max_to_vet: int = 10,
) -> pd.DataFrame:
    """Run gemini-embedding-2 + gemini-decision-1 vetting on rendered cutouts."""
    router = ModelRouter()
    real_protos: list[np.ndarray] = []
    for _, r in inj_df[inj_df["recovered"]].iterrows():
        p = Path(str(r["proto_path"]))
        if p.exists():
            real_protos.append(
                embed_cutout_stamp(router, p.read_bytes(), caption="Synthetic real moving KBO point source.")
            )

    art_protos: list[np.ndarray] = []
    for _, r in cand_df[cand_df["is_null_control"] & (cand_df["stamp_path"] != "")].head(3).iterrows():
        p = Path(str(r["stamp_path"]))
        if p.exists():
            art_protos.append(
                embed_cutout_stamp(router, p.read_bytes(), caption="Null-control false positive artifact.")
            )

    sci_with_stamps = cand_df[(~cand_df["is_null_control"]) & (cand_df["stamp_path"] != "")].head(max_to_vet)
    vet_rows: list[dict[str, Any]] = []
    for _, r in sci_with_stamps.iterrows():
        cid = str(r["candidate_id"])
        p = Path(str(r["stamp_path"]))
        meta = (
            f"Candidate {cid}: S/N={r['snr']:.2f}, clipped_S/N={r['clipped_snr']:.2f}, "
            f"pos_epoch_frac={r['pos_epoch_frac']:.2f}, median_epoch_snr={r['median_epoch_snr']:.2f}, "
            f"est_mag_vr={r['est_mag_vr']:.2f}"
        )
        res = vet_candidate(
            router=router,
            candidate_id=cid,
            stamp_png_bytes=p.read_bytes(),
            metadata_summary=meta,
            real_prototype_embeddings=real_protos or None,
            artifact_prototype_embeddings=art_protos or None,
        )
        vet_rows.append(
            {
                "candidate_id": cid,
                "snr": float(r["snr"]),
                "clipped_snr": float(r["clipped_snr"]),
                "est_mag_vr": float(r["est_mag_vr"]),
                "embedding_real_sim": res.embedding_real_similarity,
                "embedding_art_sim": res.embedding_artifact_similarity,
                "decision_summary": json.dumps(res.decision_raw, default=str)[:400],
            }
        )
        print(
            f"Vetted {cid}: real_sim={res.embedding_real_similarity:.3f}, "
            f"art_sim={res.embedding_artifact_similarity:.3f}",
            flush=True,
        )

    vet_df = pd.DataFrame(vet_rows)
    vet_df.to_csv(out_vet_csv, index=False)
    print(f"Saved AI vetting results ({len(vet_df)} candidates) to {out_vet_csv}", flush=True)
    return vet_df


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
        "--manifest",
        type=Path,
        default=None,
        help="Path to a downloaded pilot_manifest.csv for real-sky search.",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=None,
        help="Optional output CSV path for candidate table.",
    )
    parser.add_argument(
        "--cutout-dir",
        type=Path,
        default=Path("figures/pilot_cutouts"),
        help="Directory for rendered candidate cutout PNGs.",
    )
    parser.add_argument(
        "--mode",
        choices=["kbo", "mba"],
        default="kbo",
        help="Velocity cone preset: 'kbo' (1.5-5 arcsec/hr) or 'mba' (24-46 arcsec/hr).",
    )
    parser.add_argument(
        "--vet",
        action="store_true",
        help="Run gemini-embedding-2 + gemini-decision-1 vetting on surviving cutouts.",
    )
    args = parser.parse_args()

    if args.demo:
        df = run_synthetic_injection_demo(out_path=args.out)
        print(f"Synthetic injection-recovery complete: {len(df)} clustered detections.")
        if not df.empty:
            print(df.head(5).to_string(index=False))
    elif args.manifest is not None:
        out_csv = args.out or Path("data/pilot_candidates.csv")
        df = run_pilot_search(
            manifest_path=args.manifest,
            out_csv=out_csv,
            cutout_dir=args.cutout_dir,
            run_vetting=args.vet,
            mode=args.mode,
        )
        if not df.empty:
            cols = [
                "candidate_id",
                "ra_deg",
                "dec_deg",
                "snr",
                "clipped_snr",
                "pos_epoch_frac",
                "median_epoch_snr",
                "est_mag_vr",
                "is_null_control",
            ]
            print(df[cols].head(20).to_string(index=False))
    else:
        print(
            "Pass --demo for the offline synthetic benchmark, or --manifest "
            "data/pilot_manifest.csv to run the real-sky pilot search."
        )


if __name__ == "__main__":
    main()

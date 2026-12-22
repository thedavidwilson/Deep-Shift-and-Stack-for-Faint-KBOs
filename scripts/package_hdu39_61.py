"""Measure 69-frame 5-epoch astrometry, render WebP cutouts, and export ADES PSVs for HDU 39-61 Gate A PASS objects."""

from __future__ import annotations

from pathlib import Path
import warnings

from astropy.io import fits
from astropy.wcs import WCS
import numpy as np
import pandas as pd

from scripts.package_hdu23_30 import _render_webp_card, _shifted_coadd_stamp, _subpixel_peak
from src.export_ades import AdesObservation, build_ades_psv
from src.preprocess import subtract_static_template
from src.referee_gates import _load_aligned_hdu_crop
from src.shift_stack import _shift_stack_single_velocity_numpy, compute_matched_filter_maps, gaussian_psf

ASSIGNMENTS = [
    (39, "MBA", "sci_0000", "MBA0067"),
    (43, "MBA", "sci_0002", "MBA0068"),
    (44, "MBA", "sci_0005", "MBA0069"),
    (44, "MBA", "sci_0007", "MBA0070"),
    (44, "MBA", "sci_0021", "MBA0071"),
    (45, "MBA", "sci_0000", "MBA0072"),
    (45, "MBA", "sci_0003", "MBA0073"),
    (45, "MBA", "sci_0012", "MBA0074"),
    (47, "KBO", "sci_0000", "KBO0016"),
    (47, "MBA", "sci_0002", "MBA0075"),
    (48, "MBA", "sci_0000", "MBA0076"),
    (49, "KBO", "sci_0000", "KBO0017"),
    (49, "KBO", "sci_0002", "KBO0018"),
    (49, "MBA", "sci_0002", "MBA0077"),
    (50, "MBA", "sci_0000", "MBA0078"),
    (50, "MBA", "sci_0005", "MBA0079"),
    (50, "MBA", "sci_0020", "MBA0080"),
    (51, "MBA", "sci_0001", "MBA0081"),
    (53, "MBA", "sci_0000", "MBA0061"),
    (55, "KBO", "sci_0000", "KBO0012"),
    (55, "MBA", "sci_0000", "MBA0062"),
    (57, "MBA", "sci_0000", "MBA0063"),
    (57, "MBA", "sci_0011", "MBA0064"),
    (59, "KBO", "sci_0000", "KBO0013"),
    (59, "KBO", "sci_0003", "KBO0014"),
    (60, "KBO", "sci_0000", "KBO0015"),
    (60, "MBA", "sci_0000", "MBA0065"),
    (60, "MBA", "sci_0002", "MBA0066"),
    (61, "MBA", "sci_0000", "MBA0082"),
    (61, "MBA", "sci_0002", "MBA0083"),
]

BATCH_TAGS = ["hdu39_42", "hdu43_46", "hdu47_50", "hdu51_61", "hdu53_56", "hdu57_60"]


def _safe_concat(paths: list[str]) -> pd.DataFrame:
    frames = []
    for p in paths:
        try:
            df = pd.read_csv(p)
            if not df.empty:
                frames.append(df)
        except pd.errors.EmptyDataError:
            continue
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()


def main() -> None:
    """Measure 69-frame 5-epoch astrometry and export ADES PSVs + WebP cutouts for HDU 39-61."""
    warnings.filterwarnings("ignore")
    y0, y1, x0, x1 = 200, 3900, 100, 1950

    kbo_disc = _safe_concat([f"data/multiccd_kbo_{t}_candidates.csv" for t in BATCH_TAGS])
    mba_disc = _safe_concat([f"data/multiccd_mba_{t}_candidates.csv" for t in BATCH_TAGS])
    gate_pass = _safe_concat([f"data/{t}_gate_a_pass.csv" for t in BATCH_TAGS])

    kbo_obs: list[AdesObservation] = []
    mba_obs: list[AdesObservation] = []
    summary_rows = []

    hdus = sorted({a[0] for a in ASSIGNMENTS})
    for hdu in hdus:
        items = [a for a in ASSIGNMENTS if a[0] == hdu]
        df71 = pd.read_csv(f"data/photometric_manifest_hdu{hdu}_71f.csv").sort_values("mjd").reset_index(drop=True)
        df20 = pd.read_csv(f"data/photometric_manifest_hdu{hdu}.csv").sort_values("mjd").reset_index(drop=True)
        ccd_name = str(df71["ccd_name"].iloc[0])

        ref_exp = str(df20["exp_stem"].iloc[0])
        ref_row = df71[df71["exp_stem"] == ref_exp].iloc[0]
        with fits.open(ref_row["sci_path"]) as hs:
            w_ref_full = WCS(hs[1].header)
            fwhm_px = float(hs[0].header.get("FWHM", 3.2))
            magzero = float(hs[0].header.get("MAGZERO", 31.42))
        if not np.isfinite(fwhm_px) or fwhm_px < 1.5:
            fwhm_px = 3.2
        w_crop = w_ref_full.slice((slice(y0, y1), slice(x0, x1)))

        mjd0 = float(df20["mjd"].min())
        mjds = df71["mjd"].to_numpy(dtype=float)
        ts = (mjds - mjd0) * 24.0

        scis, wts = _load_aligned_hdu_crop(df71, 1, w_ref_full, y0, y1, x0, x1)
        vars_ = np.where(wts > 0, 1.0 / np.maximum(wts, 1e-12), np.nan).astype(np.float32)
        diff, var_sub = subtract_static_template(
            scis.astype(float), vars_.astype(float), template_mode="split_half", bright_star_sigma=5.0, star_dilate_pix=4
        )
        psf = gaussian_psf(fwhm_px / 2.355, 11)
        psi_all, phi_all, val_all = compute_matched_filter_maps(diff, var_sub, psf)
        h_img, w_img = diff.shape[1], diff.shape[2]

        for _, kind, cid, trk_sub in items:
            src_df = kbo_disc if kind == "KBO" else mba_disc
            row = src_df[(src_df["hdu"] == hdu) & (src_df["candidate_id"] == cid) & (~src_df["is_null_control"])].iloc[0]
            gp = gate_pass[(gate_pass["hdu"] == hdu) & (gate_pass["kind"] == kind) & (gate_pass["candidate_id"] == cid)].iloc[0]

            x_init, y_init = float(row["x0_pix"]), float(row["y0_pix"])
            vx_init, vy_init = float(row["vx_pix_per_hr"]), float(row["vy_pix_per_hr"])

            xs_trk = x_init + vx_init * ts
            ys_trk = y_init + vy_init * ts
            rx0 = max(0, int(np.floor(np.min(xs_trk))) - 30)
            rx1 = min(w_img, int(np.ceil(np.max(xs_trk))) + 30)
            ry0 = max(0, int(np.floor(np.min(ys_trk))) - 30)
            ry1 = min(h_img, int(np.ceil(np.max(ys_trk))) + 30)
            psi_roi = psi_all[:, ry0:ry1, rx0:rx1]
            phi_roi = phi_all[:, ry0:ry1, rx0:rx1]
            val_roi = val_all[:, ry0:ry1, rx0:rx1]
            x_loc_init, y_loc_init = x_init - rx0, y_init - ry0

            best = (-1.0, x_init, y_init, vx_init, vy_init, 0.0)
            for dvx in np.linspace(-0.5, 0.5, 3):
                for dvy in np.linspace(-0.5, 0.5, 3):
                    vx_t, vy_t = vx_init + float(dvx), vy_init + float(dvy)
                    snr_m, _, flux_m, _, _ = _shift_stack_single_velocity_numpy(
                        psi_roi, phi_roi, val_roi, ts, vx_t, vy_t, min_valid_frames=20
                    )
                    ix0, iy0 = int(round(x_loc_init)), int(round(y_loc_init))
                    sub_s = snr_m[max(0, iy0 - 4) : iy0 + 5, max(0, ix0 - 4) : ix0 + 5]
                    if np.any(np.isfinite(sub_s)):
                        pk = float(np.nanmax(sub_s))
                        if pk > best[0]:
                            px_loc, py_loc = _subpixel_peak(sub_s)
                            rx = max(0, ix0 - 4) + px_loc + rx0
                            ry = max(0, iy0 - 4) + py_loc + ry0
                            fl = float(flux_m[int(round(ry - ry0)), int(round(rx - rx0))])
                            best = (pk, rx, ry, vx_t, vy_t, fl)

            snr69, x_ref, y_ref, vx_ref, vy_ref, flux_ref = best
            vr_mag = float(magzero - 2.5 * np.log10(max(flux_ref, 1e-6)))
            rate_ref = float(np.hypot(vx_ref, vy_ref) * 0.263)

            bins = np.array_split(np.arange(len(ts)), 5)
            ep_obs: list[AdesObservation] = []
            ep_stamps: list[np.ndarray] = []
            ep_ras, ep_decs, ep_ts = [], [], []

            for b in bins:
                t_b = ts[b]
                mjd_mid = float(np.mean(mjds[b]))
                t_mid_hr = float(np.mean(t_b))
                snr_b, _, _, _, _ = _shift_stack_single_velocity_numpy(
                    psi_roi[b], phi_roi[b], val_roi[b], t_b, vx_ref, vy_ref, min_valid_frames=max(5, len(b) // 3)
                )
                ix_b, iy_b = int(round(x_ref - rx0)), int(round(y_ref - ry0))
                sub_b = snr_b[max(0, iy_b - 3) : iy_b + 4, max(0, ix_b - 3) : ix_b + 4]
                if np.any(np.isfinite(sub_b)):
                    px_l, py_l = _subpixel_peak(sub_b)
                    x0_b = max(0, ix_b - 3) + px_l + rx0
                    y0_b = max(0, iy_b - 3) + py_l + ry0
                else:
                    x0_b, y0_b = x_ref, y_ref

                x_ep = x0_b + vx_ref * t_mid_hr
                y_ep = y0_b + vy_ref * t_mid_hr
                sc = w_crop.pixel_to_world(x_ep, y_ep)
                ep_ras.append(float(sc.ra.deg))
                ep_decs.append(float(sc.dec.deg))
                ep_ts.append(t_mid_hr)

                ep_stamps.append(_shifted_coadd_stamp(diff[b], var_sub[b], t_b, x_ref, y_ref, vx_ref, vy_ref, half=12))
                ep_obs.append(
                    AdesObservation(
                        trk_sub=trk_sub,
                        obs_time_mjd_mid=mjd_mid,
                        ra_deg=float(sc.ra.deg),
                        dec_deg=float(sc.dec.deg),
                        rms_ra_arcsec=0.20,
                        rms_dec_arcsec=0.20,
                        mag=round(vr_mag, 2),
                        rms_mag=0.20,
                    )
                )

            t_arr = np.asarray(ep_ts)
            c_ra = np.polyfit(t_arr, np.asarray(ep_ras), 1)
            c_dec = np.polyfit(t_arr, np.asarray(ep_decs), 1)
            cosd = float(np.cos(np.deg2rad(np.mean(ep_decs))))
            rms_ra = float(np.sqrt(np.mean(((np.asarray(ep_ras) - np.polyval(c_ra, t_arr)) * 3600.0 * cosd) ** 2)))
            rms_dec = float(np.sqrt(np.mean(((np.asarray(ep_decs) - np.polyval(c_dec, t_arr)) * 3600.0) ** 2)))
            rms_ra_out = max(0.20, round(rms_ra, 2))
            rms_dec_out = max(0.20, round(rms_dec, 2))
            ep_obs = [
                AdesObservation(
                    trk_sub=o.trk_sub,
                    obs_time_mjd_mid=o.obs_time_mjd_mid,
                    ra_deg=o.ra_deg,
                    dec_deg=o.dec_deg,
                    rms_ra_arcsec=rms_ra_out,
                    rms_dec_arcsec=rms_dec_out,
                    mag=o.mag,
                    rms_mag=o.rms_mag,
                )
                for o in ep_obs
            ]

            full_stamp = _shifted_coadd_stamp(diff, var_sub, ts, x_ref, y_ref, vx_ref, vy_ref, half=12)
            _render_webp_card(
                trk_sub,
                f"{ccd_name} | 69f S/N={snr69:.2f} | {rate_ref:.2f}\"/hr | Zcal={gp['z_cal']:.2f}",
                full_stamp,
                ep_stamps,
                Path(f"figures/hdu39_61_cutouts/{trk_sub.lower()}.webp"),
            )

            if kind == "KBO":
                kbo_obs.extend(ep_obs)
            else:
                mba_obs.extend(ep_obs)

            summary_rows.append(
                {
                    "trk_sub": trk_sub,
                    "hdu": hdu,
                    "ccd_name": ccd_name,
                    "kind": kind,
                    "snr_69f": round(snr69, 2),
                    "rate_as_hr": round(rate_ref, 2),
                    "rms_ra_arcsec": round(rms_ra, 3),
                    "rms_dec_arcsec": round(rms_dec, 3),
                    "z_cal": round(float(gp["z_cal"]), 2),
                    "min_z_lobo_cal": round(float(gp["min_z_lobo_cal"]), 2),
                    "nearest_jpl_name": str(gp["nearest_jpl_name"]),
                    "nearest_jpl_sep_arcsec": float(gp["nearest_jpl_sep_arcsec"]),
                }
            )
            print(
                f"[{trk_sub}] {ccd_name}: 69f S/N={snr69:.2f}, rate={rate_ref:.2f}\"/hr, "
                f"RMS=({rms_ra:.3f}\", {rms_dec:.3f}\")",
                flush=True,
            )

    Path("data/KBO0012_0018_W84.psv").write_text(
        build_ades_psv(kbo_obs, comment="7 Gate A PASS KBOs (KBO0012-KBO0018) from NOIRLab 2019A-0337 HDU 47-60 (69 frames, 2.81 hr)."),
        encoding="utf-8",
    )
    Path("data/MBA_HDU39_61_W84.psv").write_text(
        build_ades_psv(mba_obs, comment="23 Gate A PASS sub-km MBAs (MBA0061-MBA0083) from NOIRLab 2019A-0337 HDU 39-61 (69 frames, 2.81 hr)."),
        encoding="utf-8",
    )
    sdf = pd.DataFrame(summary_rows).sort_values(["kind", "trk_sub"]).reset_index(drop=True)
    sdf.to_csv("data/hdu39_61_packaged_summary.csv", index=False)
    print("\n=== Packaged Summary ===", flush=True)
    print(sdf.to_string(index=False), flush=True)


if __name__ == "__main__":
    main()

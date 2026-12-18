"""69-frame discovery-disjoint Gate A/B verification & JPL clearance for arbitrary DECam HDUs."""

from __future__ import annotations

import argparse
from pathlib import Path
import time
import warnings

from astropy.coordinates import SkyCoord
from astropy.io import fits
import astropy.units as u
from astropy.wcs import WCS
import numpy as np
import pandas as pd

from src.clear_package_mbas import _find_field, query_jpl_sb_ident
from src.fetch_pilot import fetch_pilot_sequence
from src.preprocess import subtract_static_template
from src.referee_gates import _forced_track_stats, _load_aligned_hdu_crop, classify_gate_a
from src.shift_stack import compute_matched_filter_maps, gaussian_psf


def dedup_spatial(df: pd.DataFrame, radius_px: float = 25.0) -> pd.DataFrame:
    sci = df[~df["is_null_control"]].sort_values("snr", ascending=False).copy()
    kept = []
    for _, row in sci.iterrows():
        dup = False
        for k in kept:
            if k["hdu"] == row["hdu"] and np.hypot(k["x0_pix"] - row["x0_pix"], k["y0_pix"] - row["y0_pix"]) <= radius_px:
                dup = True
                break
        if not dup:
            kept.append(row)
    return pd.DataFrame(kept)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--hdus", type=int, nargs="+", default=[19, 20, 21, 22])
    parser.add_argument("--tag", type=str, default="hdu19_22")
    args = parser.parse_args()

    warnings.filterwarnings("ignore")
    hdus = args.hdus
    def _safe_read_dedup(p: str) -> pd.DataFrame:
        try:
            return dedup_spatial(pd.read_csv(p))
        except pd.errors.EmptyDataError:
            return pd.DataFrame()

    kbo_all = _safe_read_dedup(f"data/multiccd_kbo_{args.tag}_candidates.csv")
    mba_all = _safe_read_dedup(f"data/multiccd_mba_{args.tag}_candidates.csv")

    y0, y1, x0, x1 = 200, 3900, 100, 1950
    all_pass = []

    for hdu in hdus:
        print(f"\n================ Gate A/B HDU {hdu} ================", flush=True)
        out_dir = Path(f"data/raw/deep_20220527_hdu{hdu}")
        m71_path = Path(f"data/photometric_manifest_hdu{hdu}_71f.csv")
        if not m71_path.exists():
            for attempt in range(3):
                try:
                    fetch_pilot_sequence(
                        out_dir=out_dir,
                        manifest_path=m71_path,
                        max_exposures=75,
                        hdu=hdu,
                        proposal="2019A-0337",
                        caldat_start="2022-05-26",
                        caldat_end="2022-05-26",
                        date_start="2022-05-26T23:30:00Z",
                        date_end="2022-05-27T02:35:00Z",
                        ra_range=(214.5, 215.5),
                        dec_range=(-13.8, -12.8),
                    )
                    break
                except Exception as exc:
                    print(f"[HDU {hdu}] fetch attempt {attempt+1} failed: {exc}", flush=True)
                    if attempt == 2:
                        raise
                    time.sleep(10)

        df71 = pd.read_csv(m71_path).sort_values("mjd").reset_index(drop=True)
        df20 = pd.read_csv(f"data/photometric_manifest_hdu{hdu}.csv").sort_values("mjd").reset_index(drop=True)
        df15 = pd.read_csv(f"data/photometric_manifest_hdu{hdu}_15f.csv").sort_values("mjd").reset_index(drop=True)
        ccd_name = str(df71["ccd_name"].iloc[0])

        ref_exp = str(df20["exp_stem"].iloc[0])
        ref_row = df71[df71["exp_stem"] == ref_exp].iloc[0]
        with fits.open(ref_row["sci_path"]) as hs:
            w_ref_full = WCS(hs[1].header)
            fwhm_px = float(hs[0].header.get("FWHM", 3.2))
        if not np.isfinite(fwhm_px) or fwhm_px < 1.5:
            fwhm_px = 3.2

        mjd0 = float(df20["mjd"].min())
        ts71 = (df71["mjd"].to_numpy(dtype=float) - mjd0) * 24.0

        scis, wts = _load_aligned_hdu_crop(df71, 1, w_ref_full, y0, y1, x0, x1)
        vars_ = np.where(wts > 0, 1.0 / np.maximum(wts, 1e-12), np.nan).astype(np.float32)
        diff, var_sub = subtract_static_template(
            scis.astype(float), vars_.astype(float), template_mode="split_half", bright_star_sigma=5.0, star_dilate_pix=4
        )
        psf = gaussian_psf(fwhm_px / 2.355, 11)
        psi_all, phi_all, val_all = compute_matched_filter_maps(diff, var_sub, psf)

        disc_kbo_set = set(df20["exp_stem"].astype(str))
        disc_mba_set = set(df15["exp_stem"].astype(str))
        ho_kbo = np.array([e not in disc_kbo_set for e in df71["exp_stem"].astype(str)], dtype=bool)
        ho_mba = np.array([e not in disc_mba_set for e in df71["exp_stem"].astype(str)], dtype=bool)

        def _calibrate_blank(mask: np.ndarray, vx: float, vy: float) -> tuple[float, float]:
            zs = []
            h_img, w_img = diff.shape[1], diff.shape[2]
            for gy in range(250, h_img - 250, 200):
                for gx in range(250, w_img - 250, 115):
                    st = _forced_track_stats(
                        psi_all[mask], phi_all[mask], val_all[mask], ts71[mask], float(gx), float(gy), vx, vy
                    )
                    if st["n_valid"] >= 20 and np.isfinite(st["z_raw"]):
                        zs.append(float(st["z_raw"]))
            arr = np.asarray(zs, dtype=float)
            return float(np.mean(arr)), float(np.std(arr, ddof=1))

        mz_kbo, sz_kbo = _calibrate_blank(ho_kbo, -11.4, 0.0)
        mz_mba, sz_mba = _calibrate_blank(ho_mba, -95.0, 0.0)
        print(f"HDU {hdu} ({ccd_name}) Gate B: KBO sigma={sz_kbo:.3f} (mean={mz_kbo:.3f}), MBA sigma={sz_mba:.3f} (mean={mz_mba:.3f})", flush=True)

        gate_rows = []
        kbo_sub = kbo_all[kbo_all["hdu"] == hdu] if ("hdu" in kbo_all.columns and not kbo_all.empty) else pd.DataFrame()
        mba_sub = mba_all[mba_all["hdu"] == hdu] if ("hdu" in mba_all.columns and not mba_all.empty) else pd.DataFrame()
        for kind, sub_df, ho_mask, mz, sz in [
            ("KBO", kbo_sub, ho_kbo, mz_kbo, sz_kbo),
            ("MBA", mba_sub, ho_mba, mz_mba, sz_mba),
        ]:
            for _, c in sub_df.iterrows():
                st = _forced_track_stats(
                    psi_all[ho_mask],
                    phi_all[ho_mask],
                    val_all[ho_mask],
                    ts71[ho_mask],
                    float(c["x0_pix"]),
                    float(c["y0_pix"]),
                    float(c["vx_pix_per_hr"]),
                    float(c["vy_pix_per_hr"]),
                )
                z_raw = float(st["z_raw"])
                z_cal = (z_raw - mz) / sz if np.isfinite(z_raw) and sz > 0 else float("nan")
                lobo_cal = (np.asarray(st["lobo_zs"], dtype=float) - mz) / sz
                min_lobo_cal = float(np.min(lobo_cal)) if lobo_cal.size > 0 else float("nan")
                n_val_ho = int(st["n_valid"])
                ga = classify_gate_a(z_cal, min_lobo_cal, n_val_ho, min_frames=20)

                row_out = {
                    "hdu": hdu,
                    "ccd_name": ccd_name,
                    "kind": kind,
                    "candidate_id": c["candidate_id"],
                    "ra_deg": float(c["ra_deg"]),
                    "dec_deg": float(c["dec_deg"]),
                    "rate_as_hr": float(c["rate_as_hr"]),
                    "snr_disc": float(c["snr"]),
                    "n_valid_ho": n_val_ho,
                    "z_raw": z_raw,
                    "sigma_emp": sz,
                    "z_cal": z_cal,
                    "min_z_lobo_cal": min_lobo_cal,
                    "gate_a": ga,
                }
                gate_rows.append(row_out)
                if ga == "PASS":
                    all_pass.append(row_out)
                print(
                    f"  [{kind}] {c['candidate_id']} rate={c['rate_as_hr']:.2f}\"/hr "
                    f"n_ho={n_val_ho} z_cal={z_cal:.2f} min_lobo={min_lobo_cal:.2f} -> {ga}",
                    flush=True,
                )

        pd.DataFrame(gate_rows).to_csv(f"data/hdu{hdu}_gate_ab.csv", index=False)

    if all_pass:
        pdf = pd.DataFrame(all_pass)
        fields, rows = query_jpl_sb_ident(
            float(pdf["ra_deg"].mean()),
            float(pdf["dec_deg"].mean()),
            obs_time="2022-05-27_01:05:05",
            ra_hwidth_deg=0.7,
            dec_hwidth_deg=0.4,
            mag_limit=28,
        )
        ra_k = _find_field(fields, "Astrometric RA")
        dec_k = _find_field(fields, "Astrometric Dec")
        v_k = _find_field(fields, "Visual mag") or _find_field(fields, "V")
        recs = [dict(zip(fields, r)) for r in rows]
        kcoords = [SkyCoord(rec[ra_k], rec[dec_k].replace("'", " ").replace('"', " "), unit=(u.hourangle, u.deg)) for rec in recs]

        names, seps, vmags = [], [], []
        for _, r in pdf.iterrows():
            cm = SkyCoord(float(r["ra_deg"]) * u.deg, float(r["dec_deg"]) * u.deg)
            s_list = [float(cm.separation(kc).arcsec) for kc in kcoords]
            idx = int(np.argmin(s_list)) if s_list else -1
            if idx >= 0:
                names.append(recs[idx].get("Object name", ""))
                seps.append(round(s_list[idx], 2))
                vmags.append(recs[idx].get(v_k, ""))
            else:
                names.append("none")
                seps.append(float("nan"))
                vmags.append("")
        pdf["nearest_jpl_name"] = names
        pdf["nearest_jpl_sep_arcsec"] = seps
        pdf["nearest_jpl_vmag"] = vmags
        pdf["jpl_matches"] = [0 if s > 15.0 else 1 for s in seps]
        pdf.to_csv(f"data/{args.tag}_gate_a_pass.csv", index=False)
        print(f"\n=== {args.tag} Gate A PASS summary ({len(pdf)} objects) ===", flush=True)
        print(pdf[["hdu", "ccd_name", "kind", "candidate_id", "rate_as_hr", "z_cal", "min_z_lobo_cal", "nearest_jpl_name", "nearest_jpl_sep_arcsec", "jpl_matches"]].to_string(index=False), flush=True)
    else:
        pd.DataFrame().to_csv(f"data/{args.tag}_gate_a_pass.csv", index=False)
        print(f"\n=== {args.tag} Gate A PASS summary: 0 objects ===", flush=True)


if __name__ == "__main__":
    main()

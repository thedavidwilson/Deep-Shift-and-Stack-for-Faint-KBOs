"""Automated DECam batch discovery + contamination filter + 69-frame Gate A/B runner."""

from __future__ import annotations

import argparse
from pathlib import Path
import subprocess
import sys

import numpy as np
import pandas as pd

from src.known_exclusion import check_community_exclusions
from src.pipeline import run_pilot_search
from src.run_multiccd_kbo import run_multiccd_kbo


def main() -> None:
    parser = argparse.ArgumentParser(description="Run KBO + MBA search, filter contaminated CCDs, and run 69-frame Gate A/B.")
    parser.add_argument("--hdus", type=int, nargs="+", required=True)
    parser.add_argument("--tag", type=str, required=True)
    parser.add_argument("--max-kbo-null", type=int, default=20)
    parser.add_argument("--max-mba-null", type=int, default=10)
    args = parser.parse_args()

    hdus: list[int] = list(args.hdus)
    tag: str = args.tag

    kbo_csv = Path(f"data/multiccd_kbo_{tag}_candidates.csv")
    kbo_df = run_multiccd_kbo(hdus=hdus, out_summary_csv=kbo_csv)

    mba_frames: list[pd.DataFrame] = []
    mba_csv = Path(f"data/multiccd_mba_{tag}_candidates.csv")
    for hdu in hdus:
        print(f"\n================ MBA HDU {hdu} ================", flush=True)
        manifest_path = Path(f"data/photometric_manifest_hdu{hdu}.csv")
        manifest_df = pd.read_csv(manifest_path).sort_values("mjd").reset_index(drop=True)
        manifest_df.iloc[:15].to_csv(f"data/photometric_manifest_hdu{hdu}_15f.csv", index=False)
        ccd_name = str(manifest_df["ccd_name"].iloc[0])
        mjd0 = float(manifest_df["mjd"].min())

        df = run_pilot_search(
            manifest_path=manifest_path,
            out_csv=Path(f"data/mba_candidates_hdu{hdu}.csv"),
            cutout_dir=Path(f"figures/mba_cutouts_hdu{hdu}"),
            crop_box=(200, 3900, 100, 1950),
            mode="mba",
        )
        if not df.empty:
            df = df.copy()
            df["hdu"] = hdu
            df["ccd_name"] = ccd_name
            df["rate_as_hr"] = np.hypot(df["vx_pix_per_hr"], df["vy_pix_per_hr"]) * 0.263
            df["community_exclusion_hit"] = [
                len(check_community_exclusions(float(r["ra_deg"]), float(r["dec_deg"]), mjd0)) > 0
                for _, r in df.iterrows()
            ]
            mba_frames.append(df)
            pd.concat(mba_frames, ignore_index=True).to_csv(mba_csv, index=False)

    mba_df = pd.concat(mba_frames, ignore_index=True) if mba_frames else pd.DataFrame()
    if mba_df.empty:
        mba_df.to_csv(mba_csv, index=False)

    clean_hdus: list[int] = []
    for hdu in hdus:
        k_sub = kbo_df[kbo_df["hdu"] == hdu] if not kbo_df.empty else pd.DataFrame()
        m_sub = mba_df[mba_df["hdu"] == hdu] if not mba_df.empty else pd.DataFrame()
        k_null = int(k_sub["is_null_control"].sum()) if not k_sub.empty else 0
        k_sci = int((~k_sub["is_null_control"]).sum()) if not k_sub.empty else 0
        m_null = int(m_sub["is_null_control"].sum()) if not m_sub.empty else 0
        m_sci = int((~m_sub["is_null_control"]).sum()) if not m_sub.empty else 0
        if k_null > args.max_kbo_null or m_null > args.max_mba_null:
            print(
                f"[EXCLUDED] HDU {hdu}: KBO sci={k_sci}/null={k_null}, MBA sci={m_sci}/null={m_null}",
                flush=True,
            )
        else:
            print(
                f"[CLEAN] HDU {hdu}: KBO sci={k_sci}/null={k_null}, MBA sci={m_sci}/null={m_null}",
                flush=True,
            )
            clean_hdus.append(hdu)

    if not clean_hdus:
        print(f"\n[DONE] No clean HDUs in {hdus}; skipping Gate A/B.", flush=True)
        return

    cmd = [
        sys.executable,
        "-u",
        "scripts/verify_hdu_batch_gate_ab.py",
        "--hdus",
        *[str(h) for h in clean_hdus],
        "--tag",
        tag,
    ]
    print(f"\nRunning Gate A/B: {' '.join(cmd)}", flush=True)
    subprocess.run(cmd, check=True)

    pass_csv = Path(f"data/{tag}_gate_a_pass.csv")
    if pass_csv.exists():
        pdf = pd.read_csv(pass_csv)
        print(f"\n[ALERT] {tag} Gate A PASS: {len(pdf)} object(s)", flush=True)
        if not pdf.empty:
            print(pdf[["hdu", "ccd_name", "kind", "candidate_id", "rate_as_hr", "z_cal", "min_z_lobo_cal", "nearest_jpl_name", "nearest_jpl_sep_arcsec"]].to_string(index=False), flush=True)


if __name__ == "__main__":
    main()

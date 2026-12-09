"""Multi-CCD KBO shift-and-stack runner for the photometric DEEP 2022-05-26 sequence."""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from src.fetch_pilot import fetch_pilot_sequence
from src.known_exclusion import check_community_exclusions
from src.pipeline import run_pilot_search


def run_multiccd_kbo(
    hdus: list[int],
    max_exposures: int = 25,
    out_summary_csv: Path = Path("data/multiccd_kbo_candidates.csv"),
    crop_box: tuple[int, int, int, int] = (200, 3900, 100, 1950),
) -> pd.DataFrame:
    """Download and search multiple DECam CCD HDUs of DEEP 2022-05-26 for faint KBOs."""
    all_frames: list[pd.DataFrame] = []

    for hdu in hdus:
        print(f"\n================ HDU {hdu} ================", flush=True)
        out_dir = Path("data/raw/deep_20220527") if hdu == 1 else Path(f"data/raw/deep_20220527_hdu{hdu}")
        manifest_path = (
            Path("data/photometric_manifest.csv")
            if hdu == 1
            else Path(f"data/photometric_manifest_hdu{hdu}.csv")
        )
        if not manifest_path.exists():
            fetch_pilot_sequence(
                out_dir=out_dir,
                manifest_path=manifest_path,
                max_exposures=max_exposures,
                hdu=hdu,
                proposal="2019A-0337",
                caldat_start="2022-05-26",
                caldat_end="2022-05-26",
                date_start="2022-05-27T01:05:00Z",
                date_end="2022-05-27T02:25:00Z",
                ra_range=(214.5, 215.5),
                dec_range=(-13.8, -12.8),
            )
        manifest_df = pd.read_csv(manifest_path)
        ccd_name = str(manifest_df["ccd_name"].iloc[0])
        mjd0 = float(manifest_df["mjd"].min())

        cand_csv = Path(f"data/kbo_candidates_hdu{hdu}.csv")
        cutout_dir = Path(f"figures/kbo_cutouts_hdu{hdu}")
        df = run_pilot_search(
            manifest_path=manifest_path,
            out_csv=cand_csv,
            cutout_dir=cutout_dir,
            crop_box=crop_box,
            mode="kbo",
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
            all_frames.append(df)

            # Write incremental merged results after each CCD
            merged = pd.concat(all_frames, ignore_index=True)
            out_summary_csv.parent.mkdir(parents=True, exist_ok=True)
            merged.to_csv(out_summary_csv, index=False)

    if all_frames:
        final_df = pd.concat(all_frames, ignore_index=True)
        final_df.to_csv(out_summary_csv, index=False)
        sci = final_df[~final_df["is_null_control"]]
        null = final_df[final_df["is_null_control"]]
        print(
            f"\nMulti-CCD KBO search complete across HDUs {hdus}: "
            f"{len(sci)} science peaks, {len(null)} null-control peaks -> {out_summary_csv}",
            flush=True,
        )
        return final_df

    empty = pd.DataFrame()
    empty.to_csv(out_summary_csv, index=False)
    print(f"\nMulti-CCD KBO search complete across HDUs {hdus}: 0 candidates.", flush=True)
    return empty


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Download and run KBO shift-and-stack across multiple DECam CCD HDUs."
    )
    parser.add_argument(
        "--hdus",
        type=int,
        nargs="+",
        default=[2, 3, 4, 5, 6],
        help="List of DECam FITS HDU indices to search.",
    )
    parser.add_argument("--max-exposures", type=int, default=25)
    args = parser.parse_args()
    run_multiccd_kbo(hdus=args.hdus, max_exposures=args.max_exposures)


if __name__ == "__main__":
    main()

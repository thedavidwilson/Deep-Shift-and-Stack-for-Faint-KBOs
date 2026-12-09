"""Download and verify a single-CCD pilot DECam VR sequence from NOIRLab Archive."""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import time
from typing import Any

from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
import numpy as np
import pandas as pd
import requests

from src.archive_query import compute_ecliptic_latitude_deg

NOIRLAB_FIND_URL = "https://astroarchive.noirlab.edu/api/adv_search/find/"
NOIRLAB_RETRIEVE_URL = "https://astroarchive.noirlab.edu/api/retrieve/"


def query_noirlab_sequence(
    proposal: str = "2019A-0337",
    caldat_start: str = "2021-05-06",
    caldat_end: str = "2021-05-07",
    date_start: str = "2021-05-07T00:15:00Z",
    date_end: str = "2021-05-07T01:35:00Z",
    ra_range: tuple[float, float] = (218.5, 219.5),
    dec_range: tuple[float, float] = (-13.3, -12.3),
    prod_types: tuple[str, ...] = ("image", "wtmap", "dqmask"),
    timeout_s: int = 60,
) -> pd.DataFrame:
    """Query NOIRLab Astro Data Archive for matching ooi/oow/ood instcal files."""
    frames: list[pd.DataFrame] = []
    for ptype in prod_types:
        payload: dict[str, Any] = {
            "outfields": [
                "archive_filename",
                "md5sum",
                "ra_center",
                "dec_center",
                "dateobs_min",
                "exposure",
                "ifilter",
                "proc_type",
                "prod_type",
                "proposal",
            ],
            "search": [
                ["instrument", "decam"],
                ["proposal", proposal],
                ["proc_type", "instcal"],
                ["prod_type", ptype],
                ["ifilter", "VR", "contains"],
                ["caldat", caldat_start, caldat_end],
                ["ra_center", ra_range[0], ra_range[1]],
                ["dec_center", dec_range[0], dec_range[1]],
            ],
        }
        resp = requests.post(
            f"{NOIRLAB_FIND_URL}?limit=500&format=json",
            json=payload,
            timeout=timeout_s,
        )
        resp.raise_for_status()
        data = resp.json()
        rows = data[1:] if isinstance(data, list) and len(data) > 1 else []
        if rows:
            df = pd.DataFrame(rows)
            df = df[(df["dateobs_min"] >= date_start) & (df["dateobs_min"] <= date_end)].copy()
            if not df.empty:
                df["basename"] = df["archive_filename"].str.split("/").str[-1]
                # Exposure stem: e.g. c4d_210507_001742
                df["exp_stem"] = df["basename"].str.extract(r"^(c4d_\d{6}_\d{6})")
                frames.append(df)

    if not frames:
        return pd.DataFrame()
    return pd.concat(frames, ignore_index=True)


def pair_science_weight_dq(raw_df: pd.DataFrame, max_exposures: int = 20) -> pd.DataFrame:
    """Pair each science ``image`` exposure with its ``wtmap`` and ``dqmask`` by stem."""
    if raw_df.empty:
        return pd.DataFrame()

    sci = (
        raw_df[raw_df["prod_type"] == "image"]
        .drop_duplicates(subset=["exp_stem"])
        .sort_values("dateobs_min")
        .copy()
    )
    wt = (
        raw_df[raw_df["prod_type"] == "wtmap"]
        .drop_duplicates(subset=["exp_stem"])
        .set_index("exp_stem")["md5sum"]
        .to_dict()
    )
    dq = (
        raw_df[raw_df["prod_type"] == "dqmask"]
        .drop_duplicates(subset=["exp_stem"])
        .set_index("exp_stem")["md5sum"]
        .to_dict()
    )

    sci["wtmap_md5"] = sci["exp_stem"].map(wt)
    sci["dqmask_md5"] = sci["exp_stem"].map(dq)
    paired = sci.dropna(subset=["md5sum", "wtmap_md5", "dqmask_md5"]).head(max_exposures).copy()

    paired["s_ra"] = paired["ra_center"].astype(float)
    paired["s_dec"] = paired["dec_center"].astype(float)
    paired["ecliptic_lat_deg"] = compute_ecliptic_latitude_deg(
        paired["s_ra"].to_numpy(), paired["s_dec"].to_numpy()
    )
    paired["mjd"] = Time(paired["dateobs_min"].tolist(), format="isot", scale="utc").mjd
    return paired.reset_index(drop=True)


def download_single_hdu(
    md5sum: str,
    dest_path: Path,
    hdu: int = 1,
    timeout_s: int = 180,
    max_retries: int = 4,
) -> Path:
    """Download a single FITS HDU from NOIRLab Astro Data Archive with retry/backoff."""
    dest_path.parent.mkdir(parents=True, exist_ok=True)
    if dest_path.exists() and dest_path.stat().st_size > 10_000:
        return dest_path

    url = f"{NOIRLAB_RETRIEVE_URL}{md5sum}/?hdus={int(hdu)}"
    tmp_path = dest_path.with_suffix(dest_path.suffix + ".part")
    last_err: Exception | None = None
    for attempt in range(1, max_retries + 1):
        try:
            with requests.get(url, stream=True, timeout=timeout_s) as resp:
                resp.raise_for_status()
                with tmp_path.open("wb") as handle:
                    for chunk in resp.iter_content(chunk_size=1 << 20):
                        if chunk:
                            handle.write(chunk)
            tmp_path.replace(dest_path)
            return dest_path
        except (requests.RequestException, OSError) as err:
            last_err = err
            if tmp_path.exists():
                tmp_path.unlink(missing_ok=True)
            if attempt < max_retries:
                time.sleep(5.0 * attempt)
    raise RuntimeError(f"Failed to download {url} after {max_retries} attempts: {last_err}") from last_err


def inspect_fits_frame(
    sci_path: Path,
    wt_path: Path,
    dq_path: Path,
) -> dict[str, Any]:
    """Verify FITS readability, WCS validity, and basic background statistics."""
    with fits.open(sci_path) as hdul:
        sci_hdu = hdul[1] if len(hdul) > 1 and hdul[1].data is not None else hdul[0]
        sci_data = np.asarray(sci_hdu.data, dtype=float)
        hdr = sci_hdu.header
        wcs = WCS(hdr)
        has_celestial_wcs = bool(wcs.has_celestial)
        ccd_name = str(hdr.get("EXTNAME", hdr.get("DETPOS", "HDU1")))

    with fits.open(wt_path) as hdul:
        wt_hdu = hdul[1] if len(hdul) > 1 and hdul[1].data is not None else hdul[0]
        wt_data = np.asarray(wt_hdu.data, dtype=float)

    with fits.open(dq_path) as hdul:
        dq_hdu = hdul[1] if len(hdul) > 1 and hdul[1].data is not None else hdul[0]
        dq_data = np.asarray(dq_hdu.data, dtype=int)

    good = np.isfinite(sci_data) & np.isfinite(wt_data) & (wt_data > 0.0) & (dq_data == 0)
    good_frac = float(np.mean(good))
    if np.any(good):
        vals = sci_data[good]
        sky_med = float(np.median(vals))
        sky_mad = float(1.4826 * np.median(np.abs(vals - sky_med)))
    else:
        sky_med = float("nan")
        sky_mad = float("nan")

    return {
        "ccd_name": ccd_name,
        "naxis1": int(sci_data.shape[1]),
        "naxis2": int(sci_data.shape[0]),
        "has_celestial_wcs": has_celestial_wcs,
        "good_pixel_frac": good_frac,
        "sky_median": sky_med,
        "sky_mad": sky_mad,
    }


def fetch_pilot_sequence(
    out_dir: Path,
    manifest_path: Path,
    max_exposures: int = 20,
    hdu: int = 1,
    proposal: str = "2019A-0337",
    caldat_start: str = "2021-05-06",
    caldat_end: str = "2021-05-07",
    date_start: str = "2021-05-07T00:15:00Z",
    date_end: str = "2021-05-07T01:35:00Z",
    ra_range: tuple[float, float] = (218.5, 219.5),
    dec_range: tuple[float, float] = (-13.3, -12.3),
) -> pd.DataFrame:
    """Query, download, verify, and catalog a single-CCD DECam VR sequence."""
    raw_df = query_noirlab_sequence(
        proposal=proposal,
        caldat_start=caldat_start,
        caldat_end=caldat_end,
        date_start=date_start,
        date_end=date_end,
        ra_range=ra_range,
        dec_range=dec_range,
    )
    paired = pair_science_weight_dq(raw_df, max_exposures=max_exposures)
    if paired.empty:
        raise RuntimeError("No paired science/wtmap/dqmask DECam exposures found.")

    def _fetch_one(idx_row: tuple[int, Any]) -> dict[str, Any]:
        idx, row = idx_row
        stem = str(row["exp_stem"])
        sci_path = download_single_hdu(
            str(row["md5sum"]), out_dir / f"{stem}_ooi_hdu{hdu}.fits", hdu=hdu
        )
        wt_path = download_single_hdu(
            str(row["wtmap_md5"]), out_dir / f"{stem}_oow_hdu{hdu}.fits", hdu=hdu
        )
        dq_path = download_single_hdu(
            str(row["dqmask_md5"]), out_dir / f"{stem}_ood_hdu{hdu}.fits", hdu=hdu
        )
        qc = inspect_fits_frame(sci_path, wt_path, dq_path)
        return {
            "frame_index": int(idx),
            "exp_stem": stem,
            "proposal": str(row["proposal"]),
            "dateobs_min": str(row["dateobs_min"]),
            "mjd": float(row["mjd"]),
            "exptime_s": float(row["exposure"]),
            "s_ra": float(row["s_ra"]),
            "s_dec": float(row["s_dec"]),
            "ecliptic_lat_deg": float(row["ecliptic_lat_deg"]),
            "sci_md5": str(row["md5sum"]),
            "wtmap_md5": str(row["wtmap_md5"]),
            "dqmask_md5": str(row["dqmask_md5"]),
            "sci_path": str(sci_path),
            "wt_path": str(wt_path),
            "dq_path": str(dq_path),
            **qc,
        }

    records: list[dict[str, Any]] = []
    with ThreadPoolExecutor(max_workers=2) as pool:
        futures = {pool.submit(_fetch_one, (int(idx), row)): int(idx) for idx, row in paired.iterrows()}
        for fut in as_completed(futures):
            rec = fut.result()
            records.append(rec)
            print(
                f"[HDU {hdu} | {len(records):02d}/{len(paired):02d}] {rec['exp_stem']} ({rec['ccd_name']}): "
                f"good={rec['good_pixel_frac']:.3f}, sky_med={rec['sky_median']:.2f}, "
                f"sky_mad={rec['sky_mad']:.2f}",
                flush=True,
            )

    records.sort(key=lambda r: r["frame_index"])
    manifest = pd.DataFrame(records)
    manifest_path.parent.mkdir(parents=True, exist_ok=True)
    manifest.to_csv(manifest_path, index=False)
    return manifest


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Download and verify a single-CCD pilot DECam VR sequence."
    )
    parser.add_argument("--max-exposures", type=int, default=20)
    parser.add_argument("--hdu", type=int, default=1)
    parser.add_argument("--proposal", type=str, default="2019A-0337")
    parser.add_argument("--caldat-start", type=str, default="2021-05-06")
    parser.add_argument("--caldat-end", type=str, default="2021-05-07")
    parser.add_argument("--date-start", type=str, default="2021-05-07T00:15:00Z")
    parser.add_argument("--date-end", type=str, default="2021-05-07T01:35:00Z")
    parser.add_argument("--ra-min", type=float, default=218.5)
    parser.add_argument("--ra-max", type=float, default=219.5)
    parser.add_argument("--dec-min", type=float, default=-13.3)
    parser.add_argument("--dec-max", type=float, default=-12.3)
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=Path("data/raw/deep_20210507"),
    )
    parser.add_argument(
        "--manifest",
        type=Path,
        default=Path("data/pilot_manifest.csv"),
    )
    args = parser.parse_args()

    manifest = fetch_pilot_sequence(
        out_dir=args.out_dir,
        manifest_path=args.manifest,
        max_exposures=args.max_exposures,
        hdu=args.hdu,
        proposal=args.proposal,
        caldat_start=args.caldat_start,
        caldat_end=args.caldat_end,
        date_start=args.date_start,
        date_end=args.date_end,
        ra_range=(args.ra_min, args.ra_max),
        dec_range=(args.dec_min, args.dec_max),
    )
    print(f"\nSaved pilot manifest ({len(manifest)} exposures) to {args.manifest}")


if __name__ == "__main__":
    main()

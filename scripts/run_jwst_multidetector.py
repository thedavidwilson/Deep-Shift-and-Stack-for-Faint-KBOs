"""Scale JWST NIRCam L2 shift-and-stack across all 8 short-wavelength detectors."""

from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import warnings

from astropy.io import fits
import numpy as np
import pandas as pd
import requests

from src.jwst_pilot import run_jwst_sequence

DETECTORS = ["nrca1", "nrca2", "nrca3", "nrca4", "nrcb1", "nrcb2", "nrcb3", "nrcb4"]


def fetch_detector_from_nrcb1_template(det: str, template_manifest: Path, raw_dir: Path, manifest_path: Path) -> None:
    """Download all 15 exposures for `det` directly from MAST URIs derived from `nrcb1` manifest."""
    raw_dir.mkdir(parents=True, exist_ok=True)
    tmpl = pd.read_csv(template_manifest)
    fnames = [str(f).replace("_nrcb1_cal.fits", f"_{det}_cal.fits") for f in tmpl["filename"]]

    def _dl(fname: str) -> Path:
        dst_p = raw_dir / fname
        if dst_p.exists() and dst_p.stat().st_size > 10_000_000:
            return dst_p
        uri = f"mast:JWST/product/{fname}"
        s3_url = f"https://stpubdata.s3.amazonaws.com/jwst/public/jw01243/jw01243013001/{fname}"
        tmp_p = raw_dir / f"{fname}.part"
        with requests.get(s3_url, stream=True, timeout=180) as resp:
            if resp.status_code != 200:
                resp.close()
                resp = requests.get(
                    "https://mast.stsci.edu/api/v0.1/Download/file",
                    params={"uri": uri},
                    stream=True,
                    timeout=180,
                )
            resp.raise_for_status()
            with tmp_p.open("wb") as fh:
                for chunk in resp.iter_content(chunk_size=1024 * 1024):
                    if chunk:
                        fh.write(chunk)
        tmp_p.replace(dst_p)
        print(f"  [{det}] Downloaded {fname}", flush=True)
        return dst_p

    with ThreadPoolExecutor(max_workers=6) as pool:
        local_paths = list(pool.map(_dl, fnames))

    records = []
    for dst_p in local_paths:
        with fits.open(dst_p) as hdul:
            h0 = hdul[0].header
            h1 = hdul["SCI"].header
            sci = np.asarray(hdul["SCI"].data, dtype=float)
            dq = np.asarray(hdul["DQ"].data, dtype=int)
            good = np.isfinite(sci) & (dq == 0)
            sky_med = float(np.nanmedian(sci[good])) if np.any(good) else float("nan")
            mjd_mid = float(h1.get("MJD-AVG", h0.get("EXPSTART", 0.0)))
            ra_c = float(h1.get("CRVAL1", h0.get("TARG_RA", 0.0)))
            dec_c = float(h1.get("CRVAL2", h0.get("TARG_DEC", 0.0)))
            photmjsr = float(h1.get("PHOTMJSR", 1.0))
            pixar_sr = float(h1.get("PIXAR_SR", 2.2e-14))
            exptime = float(h0.get("EFFEXPTM", h0.get("EXPTIME", 0.0)))
        records.append(
            {
                "filename": dst_p.name,
                "path": str(dst_p),
                "mjd_mid": mjd_mid,
                "exptime_s": exptime,
                "ra_deg": ra_c,
                "dec_deg": dec_c,
                "photmjsr": photmjsr,
                "pixar_sr": pixar_sr,
                "sky_median": sky_med,
                "good_frac": float(np.mean(good)),
            }
        )
    df = pd.DataFrame(records).sort_values("mjd_mid").reset_index(drop=True)
    df.to_csv(manifest_path, index=False)
    print(f"[{det}] Saved manifest ({len(df)} frames) to {manifest_path}", flush=True)


def main() -> None:
    warnings.filterwarnings("ignore")
    tmpl_manifest = Path("data/jwst_j1030_nrcb1_manifest.csv")
    summary_rows = []
    all_cands = []

    for det in DETECTORS:
        raw_dir = Path(f"data/raw/jwst_j1030_{det}")
        manifest = Path(f"data/jwst_j1030_{det}_manifest.csv")
        out_cands = Path(f"data/jwst_j1030_{det}_candidates.csv") if det != "nrcb1" else Path("data/jwst_j1030_candidates.csv")
        out_gate_b = Path(f"reports/jwst_j1030_{det}_gate_b.json") if det != "nrcb1" else Path("reports/jwst_j1030_gate_b.json")
        out_fig = Path(f"figures/jwst_j1030_{det}_completeness.png")

        if not manifest.exists():
            print(f"[{det}] Downloading 15 exposures directly from MAST...", flush=True)
            fetch_detector_from_nrcb1_template(det, tmpl_manifest, raw_dir, manifest)

        if not out_gate_b.exists():
            print(f"[{det}] Running shift-and-stack + Gate B...", flush=True)
            run_jwst_sequence(
                manifest_path=manifest,
                out_cands=out_cands,
                out_gate_b=out_gate_b,
                out_fig=out_fig,
                label=f"J1030+0524-Tile-2 F200W {det}",
                min_valid_frames=10,
                skip_completeness=True,
            )

        gb = json.loads(out_gate_b.read_text(encoding="utf-8"))
        summary_rows.append(
            {
                "detector": det,
                "n_frames": gb["n_frames"],
                "span_hr": gb["span_hr"],
                "ecl_lat_deg": gb["ecl_lat_deg"],
                "effective_area_arcmin2": gb["effective_area_arcmin2"],
                "n_blank_tracks": gb["n_blank_tracks"],
                "mean_z": gb["mean_z"],
                "std_z": gb["std_z"],
                "n_sci": gb.get("n_sci", 0),
                "n_null": gb.get("n_null", 0),
                "gate_b_status": gb["status"],
            }
        )
        if out_cands.exists() and out_cands.stat().st_size > 2:
            cdf = pd.read_csv(out_cands)
            if len(cdf) > 0:
                cdf.insert(0, "detector", det)
                all_cands.append(cdf)

    sdf = pd.DataFrame(summary_rows)
    sdf.to_csv("data/jwst_j1030_all8_summary.csv", index=False)
    if all_cands:
        pd.concat(all_cands, ignore_index=True).to_csv("data/jwst_j1030_all8_candidates.csv", index=False)
    else:
        pd.DataFrame(
            columns=[
                "detector",
                "candidate_id",
                "ra_deg",
                "dec_deg",
                "x0",
                "y0",
                "vx_pix_hr",
                "vy_pix_hr",
                "snr",
                "z_cal",
                "clipped_snr",
                "pos_epoch_frac",
                "n_valid",
                "est_mag_ab",
            ]
        ).to_csv("data/jwst_j1030_all8_candidates.csv", index=False)

    tot_area_arcmin2 = float(sdf["effective_area_arcmin2"].sum())
    print("\n=== J1030+0524-Tile-2 8-Detector Summary ===", flush=True)
    print(sdf.to_string(index=False), flush=True)
    print(
        f"Total effective area: {tot_area_arcmin2:.3f} arcmin^2 ({tot_area_arcmin2/3600.0:.6f} deg^2), "
        f"total n_sci={int(sdf['n_sci'].sum())}, total n_null={int(sdf['n_null'].sum())}",
        flush=True,
    )


if __name__ == "__main__":
    main()

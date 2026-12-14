"""JWST NIRCam deep-field shift-and-stack pilot (MAST UNCOVER PID 2561, F115W nrcb1).

Downloads a single-detector 16-exposure NIRCam sequence (~1.88 GB), computes
L2-centric solar-elongation-corrected apparent rates, runs split-half matched-filter
shift-and-stack with 180-deg null controls, calibrates Gate B blank-track covariance,
and measures raw-frame injection-recovery depth.
"""

from __future__ import annotations

import json
from pathlib import Path
import shutil
import warnings

from astropy.coordinates import SkyCoord, get_sun
from astropy.io import fits
from astropy.time import Time
import astropy.units as u
from astropy.wcs import WCS
from astroquery.mast import Observations
import matplotlib
import numpy as np
import pandas as pd
from scipy.ndimage import affine_transform, binary_dilation

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from src.preprocess import _fit_wcs_affine_matrix, subtract_static_template
from src.referee_gates import _forced_track_stats, classify_gate_b, wilson_interval
from src.shift_stack import (
    _shift_stack_single_velocity_numpy,
    cluster_candidates_4d,
    compute_matched_filter_maps,
    gaussian_psf,
    inject_synthetic_kbo,
    jwst_l2_apparent_rate_arcsec_per_hr,
    search_velocity_grid,
)


def fetch_jwst_sequence(
    obs_id: str = "jw02561-o003_t006_nircam_clear-f115w",
    detector: str = "nrcb1",
    out_dir: Path = Path("data/raw/jwst_uncover_nrcb1"),
    manifest_path: Path = Path("data/jwst_uncover_nrcb1_manifest.csv"),
) -> pd.DataFrame:
    """Fetch all _cal.fits exposures for a JWST NIRCam visit and detector from MAST."""
    out_dir.mkdir(parents=True, exist_ok=True)
    obs = Observations.query_criteria(obs_id=obs_id)
    prods = Observations.get_product_list(obs)
    cal_rows = [
        i
        for i, row in enumerate(prods)
        if str(row["productSubGroupDescription"]) == "CAL"
        and f"{detector}_cal.fits" in str(row["productFilename"])
    ]
    sub_prods = prods[cal_rows]
    dl = Observations.download_products(sub_prods, download_dir=str(out_dir / "mast_cache"), cache=True)

    records = []
    for local_p_raw in dl["Local Path"]:
        src_p = Path(str(local_p_raw))
        dst_p = out_dir / src_p.name
        if not dst_p.exists() and src_p.exists():
            shutil.copy2(src_p, dst_p)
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
    print(f"Saved JWST {obs_id} {detector} manifest ({len(df)} frames) to {manifest_path}")
    return df


def fetch_uncover_nrcb1(
    obs_id: str = "jw02561-o003_t006_nircam_clear-f115w",
    out_dir: Path = Path("data/raw/jwst_uncover_nrcb1"),
    manifest_path: Path = Path("data/jwst_uncover_nrcb1_manifest.csv"),
) -> pd.DataFrame:
    """Fetch the 16 nrcb1 _cal.fits exposures for UNCOVER F115W from MAST."""
    return fetch_jwst_sequence(obs_id=obs_id, detector="nrcb1", out_dir=out_dir, manifest_path=manifest_path)


def run_jwst_sequence(
    manifest_path: Path = Path("data/jwst_uncover_nrcb1_manifest.csv"),
    out_cands: Path = Path("data/jwst_uncover_candidates.csv"),
    out_gate_b: Path = Path("reports/jwst_uncover_gate_b.json"),
    out_fig: Path = Path("figures/jwst_uncover_completeness.png"),
    label: str = "UNCOVER F115W nrcb1",
    min_valid_frames: int = 10,
    skip_completeness: bool = False,
) -> dict[str, object]:
    """Align, subtract, search, calibrate Gate B, and measure raw-frame completeness on a JWST sequence."""
    df = pd.read_csv(manifest_path).sort_values("mjd_mid").reset_index(drop=True)
    n_f = len(df)
    mjd0 = float(df.loc[0, "mjd_mid"])
    ts = (df["mjd_mid"].to_numpy() - mjd0) * 24.0

    # Solar elongation & ecliptic latitude at mid-visit
    from astropy.coordinates import GeocentricTrueEcliptic
    t_mid = Time(float(df["mjd_mid"].mean()), format="mjd", scale="utc")
    target_cen = SkyCoord(ra=float(df["ra_deg"].mean()) * u.deg, dec=float(df["dec_deg"].mean()) * u.deg)
    ecl_cen = target_cen.transform_to(GeocentricTrueEcliptic())
    ecl_lat_deg = float(ecl_cen.lat.deg)
    sun_g = get_sun(t_mid)
    sun_icrs = SkyCoord(ra=sun_g.ra, dec=sun_g.dec, frame="icrs")
    elong_deg = float(target_cen.separation(sun_icrs).to_value(u.deg))

    # L2 apparent rate for d in [25, 80] AU
    rates_l2 = jwst_l2_apparent_rate_arcsec_per_hr(np.array([25.0, 40.0, 80.0]), elong_deg)
    rate_min = float(rates_l2.min())
    rate_max = float(rates_l2.max())
    print(
        f"{label}: {n_f} frames, span={ts[-1]:.2f} hr, ecl_lat={ecl_lat_deg:+.2f} deg, "
        f"solar_elongation={elong_deg:.2f} deg, L2 rate range=[{rate_min:+.2f}, {rate_max:+.2f}]\"/hr"
    )

    # Align onto frame-0 WCS (1900 x 1900 interior crop, ~0.031"/px)
    with fits.open(df.loc[0, "path"]) as h0:
        w_ref_full = WCS(h0["SCI"].header)
        ny, nx = h0["SCI"].data.shape
    y0, y1 = 74, ny - 74
    x0, x1 = 74, nx - 74
    h, w = y1 - y0, x1 - x0
    w_crop = w_ref_full.slice((slice(y0, y1), slice(x0, x1)))

    scis = np.full((n_f, h, w), np.nan, dtype=float)
    vars_ = np.full((n_f, h, w), np.nan, dtype=float)
    # Zero point: 1 MJy/sr pixel sum -> Jy (1e6 * pixar_sr) -> AB mag (3631 Jy = 0 AB)
    pixar_sr = float(df.loc[0, "pixar_sr"])
    ab_zp = float(-2.5 * np.log10(pixar_sr * 1e6 / 3631.0))  # ~28.04 AB mag for 1 MJy/sr pixel sum

    for i, (_, r) in enumerate(df.iterrows()):
        with fits.open(r["path"]) as hdul:
            s = np.asarray(hdul["SCI"].data, dtype=float)
            err = np.asarray(hdul["ERR"].data, dtype=float)
            dq = np.asarray(hdul["DQ"].data, dtype=int)
            sw = WCS(hdul["SCI"].header)
        g = np.isfinite(s) & np.isfinite(err) & (err > 0) & ((dq & 1) == 0)
        sky = float(np.median(s[g]))
        mat, off = _fit_wcs_affine_matrix(w_ref_full, sw, h, w, y0, x0)
        sa = affine_transform(np.where(g, s - sky, 0.0), mat, offset=off, output_shape=(h, w), order=1)
        va = affine_transform(np.where(g, err**2, 0.0), mat, offset=off, output_shape=(h, w), order=0)
        ma = affine_transform(g.astype(float), mat, offset=off, output_shape=(h, w), order=0) > 0.5
        v = ma & np.isfinite(sa) & (va > 0)
        scis[i] = np.where(v, sa, np.nan)
        vars_[i] = np.where(v, va, np.nan)

    diff, var_sub = subtract_static_template(
        scis, vars_, template_mode="split_half", bright_star_sigma=5.0, star_dilate_pix=4
    )
    eff_area_arcmin2 = float(np.sum(np.isfinite(diff[n_f // 2])) * (0.031 / 60.0) ** 2)
    psf = gaussian_psf(1.80, 11)  # NIRCam F115W ~0.055" FWHM -> ~1.8 px

    # Build L2 ecliptic-aligned velocity grid (0.031"/px -> 1"/hr = 32.26 px/hr!)
    pix_scale = 0.031
    c_cen = w_crop.pixel_to_world(w / 2.0, h / 2.0)
    c_e = w_crop.pixel_to_world(w / 2.0 + 1.0, h / 2.0)
    # Use ecliptic-latitude-aligned trial velocities spanning [rate_min-0.4, rate_max+0.4]
    from astropy.coordinates import GeocentricTrueEcliptic
    ecl0 = c_cen.transform_to(GeocentricTrueEcliptic())
    ecl_west = SkyCoord(lon=(ecl0.lon.deg - 1.0 / 3600.0) * u.deg, lat=ecl0.lat.deg * u.deg, frame=GeocentricTrueEcliptic()).transform_to("icrs")
    px_c, py_c = w_crop.world_to_pixel(c_cen)
    px_w, py_w = w_crop.world_to_pixel(ecl_west)
    ux, uy = float(px_w - px_c), float(py_w - py_c)
    unorm = float(np.hypot(ux, uy))
    ux, uy = ux / unorm, uy / unorm
    # Perpendicular (ecliptic north) unit vector
    nx_u, ny_u = -uy, ux

    r_vals = np.linspace(rate_min - 0.25, rate_max + 0.25, 13)
    b_vals = np.linspace(-0.35, 0.35, 3)
    vel_all = [
        ((r * ux + b * nx_u) / pix_scale, (r * uy + b * ny_u) / pix_scale)
        for r in r_vals
        for b in b_vals
        if np.hypot(r, b) >= 0.30
    ]
    vel_sci = np.array(vel_all, dtype=float)
    vel_null = -vel_sci

    sci_cands = cluster_candidates_4d(
        search_velocity_grid(
            diff, var_sub, ts, psf, vel_sci,
            snr_threshold=7.0, min_clipped_snr=5.5, min_valid_frames=min_valid_frames,
            min_pos_epoch_frac=0.65, min_median_epoch_snr=0.80, is_null_control=False,
        )
    )
    null_cands = cluster_candidates_4d(
        search_velocity_grid(
            diff, var_sub, ts, psf, vel_null,
            snr_threshold=7.0, min_clipped_snr=5.5, min_valid_frames=min_valid_frames,
            min_pos_epoch_frac=0.65, min_median_epoch_snr=0.80, is_null_control=True,
        )
    )

    # Gate B: 240 blank tracks at median L2 velocity
    psi_all, phi_all, val_all = compute_matched_filter_maps(diff, var_sub, psf)
    vx_med, vy_med = float(vel_sci[len(vel_sci) // 2, 0]), float(vel_sci[len(vel_sci) // 2, 1])
    blank_zs = []
    for gy in range(150, h - 150, 75):
        for gx in range(150, w - 150, 75):
            if np.isnan(diff[n_f // 2, gy, gx]):
                continue
            st = _forced_track_stats(psi_all, phi_all, val_all, ts, float(gx), float(gy), vx_med, vy_med)
            if st["n_valid"] >= min_valid_frames and np.isfinite(st["z_raw"]):
                blank_zs.append(float(st["z_raw"]))
            if len(blank_zs) >= 240:
                break
        if len(blank_zs) >= 240:
            break

    bz = np.asarray(blank_zs, dtype=float)
    mean_z = float(np.mean(bz)) if bz.size > 0 else np.nan
    std_z = float(np.std(bz, ddof=1)) if bz.size > 1 else np.nan
    gate_b = {
        "label": label,
        "n_frames": n_f,
        "span_hr": round(float(ts[-1]), 3),
        "ecl_lat_deg": round(ecl_lat_deg, 3),
        "n_blank_tracks": len(blank_zs),
        "mean_z": round(mean_z, 3),
        "std_z": round(std_z, 3),
        "effective_area_arcmin2": round(eff_area_arcmin2, 3),
        "solar_elongation_deg": round(elong_deg, 2),
        "ab_zeropoint_1mjysr": round(ab_zp, 3),
        "n_sci": len(sci_cands),
        "n_null": len(null_cands),
        "status": classify_gate_b(mean_z, std_z, len(blank_zs)),
    }
    out_gate_b.parent.mkdir(parents=True, exist_ok=True)
    out_gate_b.write_text(json.dumps(gate_b, indent=2) + "\n", encoding="utf-8")

    comp_rows = []
    if not skip_completeness:
        # Raw-frame injection completeness on 600x600 tile at F115W = 26.5..29.5
        rng = np.random.default_rng(123)
        s_tile = scis[:, 600:1200, 600:1200]
        v_tile = vars_[:, 600:1200, 600:1200]
        mags = [26.5, 27.0, 27.5, 28.0, 28.5, 29.0, 29.5]
        for mag in mags:
            flux_mjy_sr = 10.0 ** ((ab_zp - mag) / 2.5)
            n_inj, n_rec = 100, 0
            for _ in range(10):
                cube_i = np.array(s_tile, dtype=float, copy=True)
                xs = rng.uniform(120, 480, size=10)
                ys = rng.uniform(120, 480, size=10)
                for xi, yi in zip(xs, ys):
                    cube_i = inject_synthetic_kbo(cube_i, ts, psf, float(xi), float(yi), vx_med, vy_med, flux_mjy_sr)
                di, vi = subtract_static_template(cube_i, v_tile, template_mode="split_half", bright_star_sigma=5.0, star_dilate_pix=4)
                pi, fi, vali = compute_matched_filter_maps(di, vi, psf)
                snr_i, clip_i, _, _, _ = _shift_stack_single_velocity_numpy(pi, fi, vali, ts, vx_med, vy_med, min_valid_frames=min_valid_frames)
                for xi, yi in zip(xs, ys):
                    ix, iy = int(round(xi)), int(round(yi))
                    ps = snr_i[iy - 2 : iy + 3, ix - 2 : ix + 3]
                    pc = clip_i[iy - 2 : iy + 3, ix - 2 : ix + 3]
                    if np.any(np.isfinite(ps)) and float(np.nanmax(ps)) >= 7.0 and float(np.nanmax(pc)) >= 5.5:
                        n_rec += 1
            lo_w, hi_w = wilson_interval(n_rec, n_inj)
            comp_rows.append(
                {
                    "mag_f115w": mag,
                    "n_injected": n_inj,
                    "n_recovered": n_rec,
                    "completeness": round(n_rec / n_inj, 3),
                    "wilson_lo": round(lo_w, 3),
                    "wilson_hi": round(hi_w, 3),
                }
            )

        cdf = pd.DataFrame(comp_rows)
        fig, ax = plt.subplots(figsize=(6.2, 3.8), dpi=130)
        ax.errorbar(
            cdf["mag_f115w"],
            cdf["completeness"],
            yerr=[cdf["completeness"] - cdf["wilson_lo"], cdf["wilson_hi"] - cdf["completeness"]],
            fmt="o-",
            capsize=3,
        )
        ax.axhline(0.5, color="gray", ls=":", lw=0.8)
        ax.set_xlabel("Injected JWST NIRCam F115W AB Magnitude")
        ax.set_ylabel("Raw-Frame Completeness (95% Wilson CI)")
        ax.set_title(f"{label} ({n_f}f, {ts[-1]:.1f} hr) Completeness")
        ax.set_ylim(-0.05, 1.05)
        fig.tight_layout()
        out_fig.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(out_fig)
        plt.close(fig)
        print(cdf.to_string(index=False))

    cand_rows = []
    scale_z = std_z if (np.isfinite(std_z) and std_z > 0) else 1.0
    for i, c in enumerate(sci_cands):
        sc = w_crop.pixel_to_world(float(c.x0_pix), float(c.y0_pix))
        cand_rows.append(
            {
                "candidate_id": f"jwst_sci_{i:04d}",
                "ra_deg": round(float(sc.ra.deg), 6),
                "dec_deg": round(float(sc.dec.deg), 6),
                "x0": round(float(c.x0_pix), 2),
                "y0": round(float(c.y0_pix), 2),
                "vx_pix_hr": round(float(c.vx_pix_per_hr), 3),
                "vy_pix_hr": round(float(c.vy_pix_per_hr), 3),
                "snr": round(float(c.snr), 2),
                "z_cal": round(float((c.snr - mean_z) / scale_z), 2) if np.isfinite(mean_z) else round(float(c.snr), 2),
                "clipped_snr": round(float(c.clipped_snr), 2),
                "pos_epoch_frac": round(float(c.pos_epoch_frac), 3),
                "n_valid": int(c.n_valid_frames),
                "est_mag_ab": round(float(ab_zp - 2.5 * np.log10(max(c.flux, 1e-12))), 2),
            }
        )
    pd.DataFrame(cand_rows).to_csv(out_cands, index=False)
    print("JWST GATE B:", json.dumps(gate_b, indent=2))
    print(f"JWST Search: {len(sci_cands)} science vs {len(null_cands)} null candidates")
    return {"gate_b": gate_b, "n_sci": len(sci_cands), "n_null": len(null_cands), "completeness": comp_rows}


def run_jwst_uncover_pilot(
    manifest_path: Path = Path("data/jwst_uncover_nrcb1_manifest.csv"),
    out_cands: Path = Path("data/jwst_uncover_candidates.csv"),
    out_gate_b: Path = Path("reports/jwst_uncover_gate_b.json"),
    out_fig: Path = Path("figures/jwst_uncover_completeness.png"),
) -> dict[str, object]:
    """Align, subtract, search, calibrate Gate B, and measure raw-frame completeness on UNCOVER."""
    return run_jwst_sequence(
        manifest_path=manifest_path,
        out_cands=out_cands,
        out_gate_b=out_gate_b,
        out_fig=out_fig,
        label="UNCOVER F115W nrcb1",
        min_valid_frames=10,
    )


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    if not Path("data/jwst_uncover_nrcb1_manifest.csv").exists():
        fetch_uncover_nrcb1()
    run_jwst_uncover_pilot()

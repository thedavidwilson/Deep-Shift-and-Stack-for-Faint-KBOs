"""Clear and package the 6 HDU 1 / S29 sub-km MBA candidates against JPL sb_ident.api
and the full 71-frame independent-template DECam sequence.
"""

from __future__ import annotations

import json
from pathlib import Path
import warnings

from astropy.coordinates import SkyCoord
from astropy.io import fits
import astropy.units as u
from astropy.wcs import WCS
import requests
import matplotlib
import numpy as np
import pandas as pd
from scipy.ndimage import affine_transform

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from src.export_ades import AdesObservation, build_ades_psv
from src.refine_sci0000 import _fit_wcs_affine_matrix, format_mpc80_line
from src.shift_stack import (
    _shift_stack_single_velocity_numpy,
    compute_matched_filter_maps,
    extract_shifted_cutouts,
    gaussian_psf,
)


def query_jpl_sb_ident(
    ra_deg: float,
    dec_deg: float,
    obs_time: str = "2022-05-27_01:05:05",
    ra_hwidth_deg: float = 0.2,
    dec_hwidth_deg: float = 0.2,
    mag_limit: int = 28,
) -> tuple[list[str], list[list[str]]]:
    """Query JPL sb_ident.api around a target coordinate (±0.2 deg covers all of S29)."""
    c_cen = SkyCoord(float(ra_deg) * u.deg, float(dec_deg) * u.deg)
    ra_h, ra_m, ra_s = c_cen.ra.hms
    sign = "-" if c_cen.dec.deg < 0 else "+"
    dec_d, dec_m, dec_s = c_cen.dec.signed_dms[1:]
    ra_str = f"{int(ra_h):02d}-{int(ra_m):02d}-{int(round(ra_s)):02d}"
    dec_str = f"{sign}{int(dec_d):02d}-{int(dec_m):02d}-{int(round(dec_s)):02d}"
    params = {
        "mpc-code": "W84",
        "obs-time": obs_time,
        "fov-ra-center": ra_str,
        "fov-dec-center": dec_str,
        "fov-ra-hwidth": f"{ra_hwidth_deg}",
        "fov-dec-hwidth": f"{dec_hwidth_deg}",
        "vmag-lim": str(int(mag_limit)),
        "two-pass": "true",
        "suppress-first-pass": "true",
    }
    resp = requests.get("https://ssd-api.jpl.nasa.gov/sb_ident.api", params=params, timeout=180)
    if not resp.ok:
        raise RuntimeError(f"JPL sb_ident.api {resp.status_code}: {resp.text[:300]}")
    payload = resp.json()
    return payload.get("fields_second", []), payload.get("data_second_pass", [])


def _find_field(fields: list[str], prefix: str) -> str:
    for f in fields:
        if f.startswith(prefix):
            return f
    return ""


def clear_mbas_jpl(
    candidates_csv: Path = Path("data/mba_unique_candidates.csv"),
    out_json: Path = Path("data/mba_jpl_clearance.json"),
) -> pd.DataFrame:
    """Cross-match the 6 S29 MBA candidates against JPL sb_ident.api."""
    df = pd.read_csv(candidates_csv)
    fields, rows = query_jpl_sb_ident(float(df["ra_deg"].mean()), float(df["dec_deg"].mean()))
    ra_key = _find_field(fields, "Astrometric RA")
    dec_key = _find_field(fields, "Astrometric Dec")
    vmag_key = _find_field(fields, "Visual mag") or _find_field(fields, "V")
    dra_key = _find_field(fields, "RA rate") or _find_field(fields, "dRA")
    ddec_key = _find_field(fields, "Dec rate") or _find_field(fields, "dDec")

    known_records = [dict(zip(fields, r)) for r in rows]
    known_coords = [
        SkyCoord(
            rec[ra_key],
            rec[dec_key].replace("'", " ").replace('"', " "),
            unit=(u.hourangle, u.deg),
        )
        for rec in known_records
    ]

    out_rows = []
    for _, row in df.iterrows():
        cm = SkyCoord(float(row["ra_deg"]) * u.deg, float(row["dec_deg"]) * u.deg)
        best_sep = np.inf
        best_rec: dict[str, str] | None = None
        for rec, kc in zip(known_records, known_coords):
            sep = float(cm.separation(kc).arcsec)
            if sep < best_sep:
                best_sep = sep
                best_rec = rec
        out_rows.append(
            {
                "candidate_id": row["candidate_id"],
                "ra_deg": float(row["ra_deg"]),
                "dec_deg": float(row["dec_deg"]),
                "rate_as_hr": float(row["rate_as_hr"]),
                "est_mag_vr": float(row["est_mag_vr"]),
                "snr_15f": float(row["snr"]),
                "jpl_field_count": len(known_records),
                "nearest_known_name": best_rec.get("Object name", "") if best_rec else "",
                "nearest_known_sep_arcsec": round(float(best_sep), 2) if np.isfinite(best_sep) else np.nan,
                "nearest_known_mag_v": best_rec.get(vmag_key, "") if best_rec else "",
                "nearest_known_dra_as_hr": best_rec.get(dra_key, "") if best_rec else "",
                "nearest_known_ddec_as_hr": best_rec.get(ddec_key, "") if best_rec else "",
                "jpl_status": "KNOWN_MATCH" if best_sep <= 15.0 else "CLEARED_UNCATALOGED",
            }
        )

    out_json.parent.mkdir(parents=True, exist_ok=True)
    out_json.write_text(
        json.dumps(
            {
                "total_jpl_second_pass_objects": len(known_records),
                "fields_second": fields,
                "candidates": out_rows,
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )
    res_df = pd.DataFrame(out_rows)
    print(f"JPL sb_ident.api returned {len(known_records)} known small bodies in the ±0.2 deg S29 field:")
    print(res_df[["candidate_id", "ra_deg", "dec_deg", "est_mag_vr", "nearest_known_name", "nearest_known_sep_arcsec", "nearest_known_mag_v", "jpl_status"]].to_string(index=False))
    return res_df


def _load_crop_box(
    df_frames: pd.DataFrame,
    w_ref: WCS,
    x0: int,
    x1: int,
    y0: int,
    y1: int,
) -> tuple[np.ndarray, np.ndarray]:
    """Align frames onto a local [y0:y1, x0:x1] box on S29."""
    h, w = y1 - y0, x1 - x0
    scis, wts = [], []
    for _, r in df_frames.iterrows():
        with (
            fits.open(r["sci_path"]) as hs,
            fits.open(r["wt_path"]) as hw,
            fits.open(r["dq_path"]) as hd,
        ):
            s = np.asarray(hs[1].data, float)
            wt = np.asarray(hw[1].data, float)
            dq = np.asarray(hd[1].data, int)
            sw = WCS(hs[1].header)
        g = np.isfinite(s) & np.isfinite(wt) & (wt > 0) & (dq == 0)
        sky = float(np.median(s[g]))
        mat, off = _fit_wcs_affine_matrix(w_ref, sw, h, w, y0, x0)
        sa = affine_transform(np.where(g, s - sky, 0.0), mat, offset=off, output_shape=(h, w), order=1)
        wa = affine_transform(np.where(g, wt, 0.0), mat, offset=off, output_shape=(h, w), order=0)
        ma = affine_transform(g.astype(float), mat, offset=off, output_shape=(h, w), order=0) > 0.5
        v = ma & np.isfinite(sa) & (wa > 0)
        scis.append(np.where(v, sa, np.nan))
        wts.append(np.where(v, wa, 0.0))
    return np.stack(scis, 0), np.stack(wts, 0)


def verify_and_package_mbas(
    candidates_csv: Path = Path("data/mba_unique_candidates.csv"),
    jpl_json: Path = Path("data/mba_jpl_clearance.json"),
    out_catalog: Path = Path("data/mba_cleared_catalog.csv"),
    out_mpc80: Path = Path("data/mpc_MBA_S29.obs"),
    out_psv: Path = Path("data/MBA_S29_W84.psv"),
    out_fig: Path = Path("figures/mba_s29_verification.png"),
) -> pd.DataFrame:
    """Verify all 6 S29 MBA candidates on the 71-frame independent-template sequence and export ADES PSV."""
    df = pd.read_csv(candidates_csv)
    jpl_data = json.loads(jpl_json.read_text(encoding="utf-8"))
    jpl_map = {c["candidate_id"]: c for c in jpl_data["candidates"]}

    m_disc = pd.read_csv("data/photometric_manifest.csv").sort_values("mjd").reset_index(drop=True)
    mjd_anchor = float(m_disc.loc[0, "mjd"])
    w27_full = WCS(fits.getheader(m_disc.loc[0, "sci_path"], 1))

    m_all = pd.read_csv("data/photometric_manifest_hdu1_71f.csv").sort_values("mjd").reset_index(drop=True)
    m26 = pd.read_csv("data/recovery_20220525_hdu1_manifest.csv")
    m26 = m26[m26["sky_median"] < 1500].sort_values("mjd").reset_index(drop=True)
    ts_all = (m_all["mjd"].to_numpy() - mjd_anchor) * 24.0
    psf = gaussian_psf(3.40, 15)

    n_cand = len(df)
    fig, axes = plt.subplots(n_cand, 3, figsize=(9.6, 2.5 * n_cand), dpi=130)
    if n_cand == 1:
        axes = axes[None, :]

    catalog_rows: list[dict[str, object]] = []
    all_mpc80: list[str] = []
    all_ades: list[AdesObservation] = []
    verified_idx = 0

    for idx, row in df.iterrows():
        cid = str(row["candidate_id"])
        px_w, py_w = w27_full.world_to_pixel(
            SkyCoord(float(row["ra_deg"]) * u.deg, float(row["dec_deg"]) * u.deg)
        )
        cx_full = float(px_w)
        cy_full = float(py_w)
        vx0 = float(row["vx_pix_per_hr"])
        vy0 = float(row["vy_pix_per_hr"])

        # Determine frames where predicted position stays >= 25 px inside S29 [0..2046, 0..4094]
        px_pred = cx_full + vx0 * ts_all
        py_pred = cy_full + vy0 * ts_all
        on_chip = (px_pred >= 25) & (px_pred <= 2020) & (py_pred >= 25) & (py_pred <= 4065)
        m_sub = m_all[on_chip].reset_index(drop=True)
        ts = ts_all[on_chip]

        # Tight bounding box around the on-chip track + 35 px margin
        x0 = max(0, int(np.floor(np.min(px_pred[on_chip]) - 35)))
        x1 = min(2046, int(np.ceil(np.max(px_pred[on_chip]) + 35)))
        y0 = max(0, int(np.floor(np.min(py_pred[on_chip]) - 35)))
        y1 = min(4094, int(np.ceil(np.max(py_pred[on_chip]) + 35)))
        w_box = w27_full.slice((slice(y0, y1), slice(x0, x1)))
        bx0 = cx_full - x0
        by0 = cy_full - y0

        s_all, w_all = _load_crop_box(m_sub, w27_full, x0, x1, y0, y1)
        s26, _ = _load_crop_box(m26, w27_full, x0, x1, y0, y1)
        med26 = np.nanmedian(s26, axis=0)
        bg_med = float(np.nanmedian(med26))
        bg_mad = float(1.4826 * np.nanmedian(np.abs(med26 - bg_med)))
        from scipy.ndimage import binary_dilation
        star_mask = binary_dilation(np.isfinite(med26) & (np.abs(med26 - bg_med) > 5.0 * bg_mad), iterations=4)

        diff = s_all - med26[None, :, :]
        diff[:, star_mask] = np.nan
        var = np.where(
            np.isfinite(diff) & (w_all > 0),
            (1.0 / np.where(w_all > 0, w_all, 1.0)) * (1.0 + np.pi / 6.0),
            np.nan,
        )
        psi, phi, valid = compute_matched_filter_maps(diff, var, psf)

        # Stationary (0,0) check at the exact discovery pixel (bx0, by0)
        snr_stat, _, _, _, _ = _shift_stack_single_velocity_numpy(
            psi, phi, valid, ts, 0.0, 0.0, min_valid_frames=max(8, len(ts) // 3)
        )
        iy0 = int(np.clip(round(by0), 0, snr_stat.shape[0] - 1))
        ix0 = int(np.clip(round(bx0), 0, snr_stat.shape[1] - 1))
        stat_snr = float(snr_stat[iy0, ix0]) if np.isfinite(snr_stat[iy0, ix0]) else 0.0

        # Coarse-to-fine velocity refinement around (vx0, vy0) over [-10, +10] pix/hr
        best_snr = -np.inf
        best = (bx0, by0, vx0, vy0, 0.0, 0.0)
        for dvx in np.arange(-10.0, 10.1, 2.0):
            for dvy in np.arange(-10.0, 10.1, 2.0):
                vx_t, vy_t = vx0 + float(dvx), vy0 + float(dvy)
                snr_m, clip_m, flux_m, _, _ = _shift_stack_single_velocity_numpy(
                    psi, phi, valid, ts, vx_t, vy_t, min_valid_frames=max(8, len(ts) // 3)
                )
                patch = snr_m[max(0, iy0 - 4) : iy0 + 5, max(0, ix0 - 4) : ix0 + 5]
                if not np.any(np.isfinite(patch)):
                    continue
                py_l, px_l = np.unravel_index(int(np.nanargmax(patch)), patch.shape)
                val = float(patch[py_l, px_l])
                if val > best_snr:
                    gy = max(0, iy0 - 4) + py_l
                    gx = max(0, ix0 - 4) + px_l
                    best_snr = val
                    best = (float(gx), float(gy), vx_t, vy_t, float(clip_m[gy, gx]), float(flux_m[gy, gx]))

        _, _, cvx, cvy, _, _ = best
        for dvx in np.arange(-1.5, 1.51, 0.5):
            for dvy in np.arange(-1.5, 1.51, 0.5):
                vx_t, vy_t = cvx + float(dvx), cvy + float(dvy)
                snr_m, clip_m, flux_m, _, _ = _shift_stack_single_velocity_numpy(
                    psi, phi, valid, ts, vx_t, vy_t, min_valid_frames=max(8, len(ts) // 3)
                )
                patch = snr_m[max(0, iy0 - 4) : iy0 + 5, max(0, ix0 - 4) : ix0 + 5]
                if not np.any(np.isfinite(patch)):
                    continue
                py_l, px_l = np.unravel_index(int(np.nanargmax(patch)), patch.shape)
                val = float(patch[py_l, px_l])
                if val > best_snr:
                    gy = max(0, iy0 - 4) + py_l
                    gx = max(0, ix0 - 4) + px_l
                    best_snr = val
                    best = (float(gx), float(gy), vx_t, vy_t, float(clip_m[gy, gx]), float(flux_m[gy, gx]))

        bx, by, bvx, bvy, bclip, bflux = best
        c0 = w_box.pixel_to_world(bx, by)
        c1 = w_box.pixel_to_world(bx + bvx, by + bvy)
        dra_as_hr = float((c1.ra.deg - c0.ra.deg) * np.cos(np.deg2rad(c0.dec.deg)) * 3600.0)
        ddec_as_hr = float((c1.dec.deg - c0.dec.deg) * 3600.0)
        rate_as_hr = float(np.hypot(dra_as_hr, ddec_as_hr))
        mag_est = float(31.42 - 2.5 * np.log10(max(bflux, 1e-6)))
        span_hr = float(ts[-1] - ts[0])

        st_all = extract_shifted_cutouts(
            diff, ts - ts[0], bx + bvx * ts[0], by + bvy * ts[0], bvx, bvy, stamp_size=21
        )
        lc = st_all["light_curve"]
        pos_c = int(np.sum(lc > 0))
        pos_frac = pos_c / max(len(lc), 1)

        # Sub-stack epochs (up to 5 epochs of >= 4 frames each)
        n_sub = min(5, max(3, len(m_sub) // 6))
        edges = np.linspace(0, len(m_sub), n_sub + 1, dtype=int)
        sub_obs: list[tuple[float, float, float, float]] = []
        residuals_as: list[float] = []
        for k in range(n_sub):
            lo, hi = int(edges[k]), int(edges[k + 1])
            if hi - lo < 3:
                continue
            snr_sub, _, _, _, _ = _shift_stack_single_velocity_numpy(
                psi[lo:hi], phi[lo:hi], valid[lo:hi], ts[lo:hi], bvx, bvy, min_valid_frames=3
            )
            t_mid_hr = float(np.mean(ts[lo:hi]))
            # Measure peak at predicted position at t=0 (since _shift_stack_single_velocity_numpy aligns to t=0)
            p_sub = snr_sub[max(0, int(round(by)) - 3) : int(round(by)) + 4, max(0, int(round(bx)) - 3) : int(round(bx)) + 4]
            if not np.any(np.isfinite(p_sub)):
                continue
            py_l, px_l = np.unravel_index(int(np.nanargmax(p_sub)), p_sub.shape)
            dx_r = float(px_l - min(3, int(round(bx))))
            dy_r = float(py_l - min(3, int(round(by))))
            residuals_as.append(float(np.hypot(dx_r, dy_r) * 0.263))
            mjd_mid = float(np.mean(m_sub["mjd"].iloc[lo:hi])) + 120.0 / 172800.0
            sky_mid = w_box.pixel_to_world(bx + dx_r + bvx * t_mid_hr, by + dy_r + bvy * t_mid_hr)
            sub_obs.append((mjd_mid, float(sky_mid.ra.deg), float(sky_mid.dec.deg), float(p_sub[py_l, px_l])))

        rms_as = float(np.sqrt(np.mean(np.square(residuals_as)))) if residuals_as else 0.50
        confirmed = bool(best_snr >= 7.0 and bclip >= 6.0 and pos_frac >= 0.65 and (best_snr - stat_snr) >= 2.0 and len(sub_obs) >= 3)
        desig = ""
        if confirmed:
            verified_idx += 1
            desig = f"MBA{verified_idx:04d}"
            for mjd_m, ra_m, dec_m, _ in sub_obs:
                all_mpc80.append(format_mpc80_line(desig, mjd_m, ra_m, dec_m, mag_est))
                all_ades.append(
                    AdesObservation(
                        trk_sub=desig,
                        obs_time_mjd_mid=mjd_m,
                        ra_deg=ra_m,
                        dec_deg=dec_m,
                        rms_ra_arcsec=round(max(0.20, rms_as), 2),
                        rms_dec_arcsec=round(max(0.20, rms_as), 2),
                        mag=round(mag_est, 2),
                        rms_mag=0.20,
                        band="w",
                        stn="W84",
                        mode="CCD",
                        ast_cat="Gaia2",
                        phot_cat="Gaia2",
                        notes="K",
                    )
                )

        jpl_info = jpl_map.get(cid, {})
        catalog_rows.append(
            {
                "candidate_id": cid,
                "designation": desig if desig else "REJECTED",
                "status": "CONFIRMED_UNCATALOGED" if confirmed else "REJECTED",
                "ra_deg_anchor": round(float(c0.ra.deg), 6),
                "dec_deg_anchor": round(float(c0.dec.deg), 6),
                "n_onchip_frames": len(m_sub),
                "arc_hr": round(span_hr, 2),
                "snr_ext_moving": round(best_snr, 2),
                "snr_ext_clipped": round(bclip, 2),
                "snr_ext_stationary": round(stat_snr, 2),
                "pos_epochs": f"{pos_c}/{len(lc)}",
                "pos_epoch_frac": round(pos_frac, 3),
                "rate_as_hr": round(rate_as_hr, 2),
                "dra_cosdec_as_hr": round(dra_as_hr, 2),
                "ddec_as_hr": round(ddec_as_hr, 2),
                "est_mag_vr": round(mag_est, 2),
                "n_substacks": len(sub_obs),
                "astrometric_rms_arcsec": round(rms_as, 3),
                "jpl_status": jpl_info.get("jpl_status", ""),
                "nearest_known_name": jpl_info.get("nearest_known_name", ""),
                "nearest_known_sep_arcsec": jpl_info.get("nearest_known_sep_arcsec", np.nan),
            }
        )

        # Plot row
        img = st_all["clipped"]
        fin = img[np.isfinite(img)]
        vmin, vmax = np.percentile(fin, [5, 99]) if fin.size > 0 else (-10, 10)
        axes[idx, 0].imshow(img, origin="lower", cmap="gray", vmin=vmin, vmax=vmax)
        axes[idx, 0].axvline(10, color="cyan", lw=0.6, alpha=0.5)
        axes[idx, 0].axhline(10, color="cyan", lw=0.6, alpha=0.5)
        axes[idx, 0].set_title(f"{cid} -> {desig or 'REJECTED'}\nS/N={best_snr:.1f} (clip {bclip:.1f})", fontsize=8)
        axes[idx, 0].set_xticks([])
        axes[idx, 0].set_yticks([])

        stat_img = diff[:, max(0, iy0 - 10) : iy0 + 11, max(0, ix0 - 10) : ix0 + 11]
        stat_med = np.nanmedian(stat_img, axis=0) if stat_img.shape[1] > 0 and stat_img.shape[2] > 0 else np.zeros((21, 21))
        axes[idx, 1].imshow(stat_med, origin="lower", cmap="gray", vmin=vmin, vmax=vmax)
        axes[idx, 1].axvline(10, color="orange", lw=0.6, alpha=0.5)
        axes[idx, 1].axhline(10, color="orange", lw=0.6, alpha=0.5)
        axes[idx, 1].set_title(f"Stationary (0,0)\nS/N={stat_snr:.1f}", fontsize=8)
        axes[idx, 1].set_xticks([])
        axes[idx, 1].set_yticks([])

        axes[idx, 2].plot(ts, lc, "o-", ms=2.3, lw=0.8)
        axes[idx, 2].axhline(0.0, color="gray", ls=":", lw=0.7)
        axes[idx, 2].set_title(f"{pos_c}/{len(lc)} pos ({span_hr:.2f} hr, VR~{mag_est:.2f})", fontsize=8)
        axes[idx, 2].tick_params(labelsize=7)

    fig.suptitle("HDU 1 / S29 Sub-km MBA Candidates — Independent-Template Verification", fontsize=10)
    fig.tight_layout()
    out_fig.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_fig)
    plt.close(fig)

    cat_df = pd.DataFrame(catalog_rows)
    cat_df.to_csv(out_catalog, index=False)
    out_mpc80.write_text("\n".join(all_mpc80) + "\n", encoding="utf-8")
    if all_ades:
        psv_text = build_ades_psv(
            all_ades,
            comment=(
                f"Verified sub-km MBA candidates ({verified_idx} objects) from NOIRLab 2019A-0337 "
                "DECam VR HDU 1 / S29 using independent 2022-05-26 template."
            ),
        )
        out_psv.write_text(psv_text, encoding="utf-8")
    print(cat_df[["candidate_id", "designation", "status", "n_onchip_frames", "arc_hr", "snr_ext_moving", "snr_ext_stationary", "pos_epochs", "est_mag_vr", "astrometric_rms_arcsec", "nearest_known_sep_arcsec"]].to_string(index=False))
    return cat_df


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    if not Path("data/mba_jpl_clearance.json").exists():
        clear_mbas_jpl()
    verify_and_package_mbas()

"""Query NOIRLab Astro Data Archive for archival DECam linking epochs (2019-2026)
around KBO0001 and KBO0002.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

from astropy.constants import GM_sun
from astropy.coordinates import SkyCoord, get_body_barycentric_posvel
from astropy.time import Time
import astropy.units as u
import numpy as np
import pandas as pd
import requests

from src.clear_package_mbas import _find_field, query_jpl_sb_ident
from src.preprocess import load_and_align_sequence
from src.referee_gates import (
    _forced_track_stats,
    _load_aligned_hdu_crop,
    classify_gate_a,
    classify_gate_b,
    compute_solar_elongation_and_bound_limits,
)
from src.shift_stack import (
    _shift_stack_single_velocity_numpy,
    cluster_candidates_4d,
    compute_matched_filter_maps,
    extract_shifted_cutouts,
    gaussian_psf,
    search_velocity_grid,
)

NOIRLAB_FIND_URL = "https://astroarchive.noirlab.edu/api/adv_search/find/"


def find_archival_linking_nights(
    ra_range: tuple[float, float] = (211.0, 219.0),
    dec_range: tuple[float, float] = (-15.5, -10.5),
    caldat_start: str = "2019-01-01",
    caldat_end: str = "2026-12-01",
    out_csv: Path = Path("data/archival_linking_nights.csv"),
) -> pd.DataFrame:
    """List all DECam instcal exposures (>60s) in the DEEP KBO0001/0002 search corridor."""
    payload: dict[str, Any] = {
        "outfields": [
            "archive_filename",
            "ra_center",
            "dec_center",
            "dateobs_min",
            "caldat",
            "exposure",
            "ifilter",
            "proposal",
        ],
        "search": [
            ["instrument", "decam"],
            ["proc_type", "instcal"],
            ["prod_type", "image"],
            ["caldat", caldat_start, caldat_end],
            ["ra_center", ra_range[0], ra_range[1]],
            ["dec_center", dec_range[0], dec_range[1]],
            ["exposure", 60.0, 1200.0],
        ],
    }
    resp = requests.post(f"{NOIRLAB_FIND_URL}?limit=5000", json=payload, timeout=120)
    resp.raise_for_status()
    rows = resp.json()[1:]
    if not rows:
        print("No exposures returned.")
        return pd.DataFrame()

    df = pd.DataFrame(rows)
    df["mjd"] = Time(df["dateobs_min"].tolist(), format="isot", scale="utc").mjd
    df["dt_days_from_20220527"] = df["mjd"] - 59726.053657
    # Predict heliocentric drift ~0.9 deg/yr westward in RA (approximate corridor filter)
    dt_yr = df["dt_days_from_20220527"] / 365.25
    pred_ra = 214.78 - 0.90 * dt_yr
    df["ra_offset_from_corridor_deg"] = (df["ra_center"] - pred_ra).abs()

    # Keep fields whose DECam 2.2 deg FOV (radius 1.1 deg) overlaps the predicted corridor
    # Note: KBO0001/0002 are ~0.85 deg north of pointing center (214.95, -13.30)
    summary = (
        df.groupby(["caldat", "proposal", "ifilter"], as_index=False)
        .agg(
            n_exp=("archive_filename", "count"),
            med_exptime=("exposure", "median"),
            ra_med=("ra_center", "median"),
            dec_med=("dec_center", "median"),
            dt_days=("dt_days_from_20220527", "median"),
            corridor_offset_deg=("ra_offset_from_corridor_deg", "min"),
            span_hr=("mjd", lambda x: float((x.max() - x.min()) * 24.0)),
        )
        .sort_values(["n_exp", "caldat"], ascending=[False, True])
        .reset_index(drop=True)
    )
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    summary.to_csv(out_csv, index=False)
    print(f"Found {len(df)} exposures across {len(summary)} (caldat, proposal, filter) groups.")
    print(summary.head(30).to_string(index=False))
    return summary


def evaluate_bound_orbit_linking_overlap(
    nights_csv: Path = Path("data/archival_linking_nights.csv"),
    out_csv: Path = Path("data/archival_linking_candidates.csv"),
    min_exp: int = 20,
) -> pd.DataFrame:
    """Propagate bound-orbit families of KBO0001 and KBO0002 to all deep archival nights."""
    mu = GM_sun.to_value(u.au**3 / u.s**2)
    t0 = Time(59726.053657, format="mjd", scale="utc")
    re0, ve0 = get_body_barycentric_posvel("earth", t0)
    re0_au = re0.xyz.to_value(u.au)
    ve0_aus = ve0.xyz.to_value(u.au / u.s)

    df_arch = pd.read_csv(nights_csv)
    df_deep = df_arch[df_arch["n_exp"] >= min_exp].copy()
    results: list[dict[str, object]] = []

    for name, ra0, dec0, dra_as_hr, ddec_as_hr in [
        ("KBO0001", 214.868638, -12.445213, -3.070, 0.948),
        ("KBO0002", 214.683233, -12.458527, -2.233, 0.532),
    ]:
        ra_r, dec_r = np.deg2rad(ra0), np.deg2rad(dec0)
        u_los = np.array([np.cos(dec_r) * np.cos(ra_r), np.cos(dec_r) * np.sin(ra_r), np.sin(dec_r)])
        e_ra = np.array([-np.sin(ra_r), np.cos(ra_r), 0.0])
        e_dec = np.array([-np.sin(dec_r) * np.cos(ra_r), -np.sin(dec_r) * np.sin(ra_r), np.cos(dec_r)])
        dra_rad_s = (dra_as_hr / 3600.0) * np.pi / 180.0 / 3600.0
        ddec_rad_s = (ddec_as_hr / 3600.0) * np.pi / 180.0 / 3600.0

        bound_orbits: list[tuple[float, np.ndarray, np.ndarray]] = []
        for delta in np.linspace(15.0, 90.0, 300):
            p0 = re0_au + delta * u_los
            r0 = float(np.linalg.norm(p0))
            v_perp = ve0_aus + delta * (dra_rad_s * e_ra + ddec_rad_s * e_dec)
            v_tan = v_perp - np.dot(v_perp, u_los) * u_los
            v_esc2 = 2.0 * mu / r0
            if np.dot(v_tan, v_tan) < 0.98 * v_esc2:
                vr_max = float(np.sqrt(0.98 * v_esc2 - np.dot(v_tan, v_tan)))
                for vr in np.linspace(-0.7 * vr_max, 0.7 * vr_max, 5):
                    bound_orbits.append((delta, p0, v_tan + vr * u_los))

        print(f"=== {name}: {len(bound_orbits)} bound-orbit samples (delta=[{bound_orbits[0][0]:.1f}, {bound_orbits[-1][0]:.1f}] AU) ===")
        for _, row in df_deep.iterrows():
            if row["caldat"] == "2022-05-26":
                continue
            t1 = Time(59726.053657 + float(row["dt_days"]), format="mjd", scale="utc")
            dt_s = (t1 - t0).to_value(u.s)
            re1_au = get_body_barycentric_posvel("earth", t1)[0].xyz.to_value(u.au)
            c_fov = SkyCoord(float(row["ra_med"]) * u.deg, float(row["dec_med"]) * u.deg)
            seps, ras_o, decs_o = [], [], []
            for _, p0, v0 in bound_orbits[::5]:
                p_mid = p0 + 0.5 * dt_s * v0
                a_mid = -mu * p_mid / (float(np.linalg.norm(p_mid)) ** 3)
                p1 = p0 + dt_s * (v0 + 0.5 * dt_s * a_mid)
                rho1 = p1 - re1_au
                c1 = SkyCoord(x=rho1[0] * u.au, y=rho1[1] * u.au, z=rho1[2] * u.au, representation_type="cartesian").spherical
                seps.append(float(SkyCoord(c1.lon, c1.lat).separation(c_fov).deg))
                ras_o.append(float(c1.lon.deg))
                decs_o.append(float(c1.lat.deg))
            min_sep = float(min(seps))
            if min_sep <= 1.05:
                results.append(
                    {
                        "target": name,
                        "caldat": row["caldat"],
                        "proposal": row["proposal"],
                        "ifilter": row["ifilter"],
                        "n_exp": int(row["n_exp"]),
                        "dt_days": round(float(row["dt_days"]), 1),
                        "min_sep_deg": round(min_sep, 3),
                        "fov_ra": round(float(row["ra_med"]), 3),
                        "fov_dec": round(float(row["dec_med"]), 3),
                        "pred_ra_min": round(float(min(ras_o)), 3),
                        "pred_ra_max": round(float(max(ras_o)), 3),
                        "pred_dec_min": round(float(min(decs_o)), 3),
                        "pred_dec_max": round(float(max(decs_o)), 3),
                    }
                )
    out_df = pd.DataFrame(results).sort_values(["target", "n_exp"], ascending=[True, False])
    out_df.to_csv(out_csv, index=False)
    print(out_df.to_string(index=False))
    return out_df


def search_2021_linking_hdu15(
    manifest_csv: Path = Path("data/linking_20210516_hdu15_manifest.csv"),
    out_csv: Path = Path("data/linking_20210516_hdu15_candidates.csv"),
) -> pd.DataFrame:
    """Search the 40-frame 2021-05-16 HDU 15 (S16) sequence for KBO0002 linking candidates."""
    cube = load_and_align_sequence(
        manifest_csv,
        crop_box=(100, 3994, 50, 1996),
        template_mode="split_half",
    )
    psf = gaussian_psf(cube.fwhm_pix, 15)
    vxs = np.linspace(-3.5, -1.0, 5)
    vys = np.linspace(-10.5, -7.0, 6)
    vel_sci = np.array([(float(vx), float(vy)) for vx in vxs for vy in vys], dtype=float)
    vel_null = -vel_sci

    print(
        f"Aligned {len(cube.kept_stems)} frames on 2021-05-16 HDU 15 "
        f"(FWHM={cube.fwhm_pix:.2f} px, MAGZERO={cube.magzero:.2f}); searching {len(vel_sci)} sci + {len(vel_null)} null velocities..."
    )
    sci_cands = cluster_candidates_4d(
        search_velocity_grid(
            cube.images,
            cube.variances,
            cube.times_hours,
            psf,
            vel_sci,
            snr_threshold=6.5,
            min_clipped_snr=5.5,
            min_pos_epoch_frac=0.65,
            min_median_epoch_snr=0.80,
            is_null_control=False,
        )
    )
    null_cands = cluster_candidates_4d(
        search_velocity_grid(
            cube.images,
            cube.variances,
            cube.times_hours,
            psf,
            vel_null,
            snr_threshold=6.5,
            min_clipped_snr=5.5,
            min_pos_epoch_frac=0.65,
            min_median_epoch_snr=0.80,
            is_null_control=True,
        )
    )
    rows = []
    for i, c in enumerate(sci_cands):
        sky = cube.ref_wcs.pixel_to_world(c.x0_pix, c.y0_pix)
        sky1 = cube.ref_wcs.pixel_to_world(c.x0_pix + c.vx_pix_per_hr, c.y0_pix + c.vy_pix_per_hr)
        dra = float((sky1.ra.deg - sky.ra.deg) * np.cos(np.deg2rad(sky.dec.deg)) * 3600.0)
        ddec = float((sky1.dec.deg - sky.dec.deg) * 3600.0)
        mag = float(cube.magzero - 2.5 * np.log10(max(c.flux, 1e-6)))
        rows.append(
            {
                "id": f"link21_sci_{i:04d}",
                "ra_deg": round(float(sky.ra.deg), 6),
                "dec_deg": round(float(sky.dec.deg), 6),
                "snr": round(float(c.snr), 2),
                "clipped_snr": round(float(c.clipped_snr), 2),
                "pos_epoch_frac": round(float(c.pos_epoch_frac), 3),
                "dra_cosdec_as_hr": round(dra, 3),
                "ddec_as_hr": round(ddec, 3),
                "rate_as_hr": round(float(np.hypot(dra, ddec)), 3),
                "est_mag_vr": round(mag, 2),
            }
        )
    out_df = pd.DataFrame(rows)
    out_df.to_csv(out_csv, index=False)
    print(f"2021-05-16 HDU 15 results: {len(sci_cands)} science candidates vs {len(null_cands)} null-control candidates")
    if not out_df.empty:
        print(out_df.to_string(index=False))
    return out_df


def verify_2021_linking_candidates(
    cand_csv: Path = Path("data/linking_20210516_hdu15_candidates.csv"),
    manifest_csv: Path = Path("data/linking_20210516_hdu15_manifest.csv"),
) -> None:
    """Clear 2021-05-16 HDU 15 candidates in JPL sb_ident.api and test stationary vs moving."""
    df = pd.read_csv(cand_csv)
    if df.empty:
        print("No 2021-05-16 candidates to verify.")
        return

    fields, rows = query_jpl_sb_ident(
        float(df["ra_deg"].mean()),
        float(df["dec_deg"].mean()),
        obs_time="2021-05-17_00:00:29",
        ra_hwidth_deg=0.25,
        dec_hwidth_deg=0.15,
        mag_limit=28,
    )
    ra_k = _find_field(fields, "Astrometric RA")
    dec_k = _find_field(fields, "Astrometric Dec")
    v_k = _find_field(fields, "Visual mag") or _find_field(fields, "V")
    recs = [dict(zip(fields, r)) for r in rows]
    kcoords = [
        SkyCoord(
            rc[ra_k],
            rc[dec_k].replace("'", " ").replace('"', " "),
            unit=(u.hourangle, u.deg),
        )
        for rc in recs
    ]
    print(f"JPL sb_ident.api returned {len(recs)} known objects on 2021-05-17 00:00:29:")
    for _, r in df.head(4).iterrows():
        cm = SkyCoord(float(r["ra_deg"]) * u.deg, float(r["dec_deg"]) * u.deg)
        seps = [float(cm.separation(kc).arcsec) for kc in kcoords]
        i = int(np.argmin(seps)) if seps else -1
        print(
            f"  {r['id']} S/N={r['snr']:.2f} ({r['ra_deg']:.5f}, {r['dec_deg']:.5f}): "
            f"nearest={recs[i].get('Object name') if i >= 0 else 'none'} at {seps[i]:.2f}\" "
            f"V={recs[i].get(v_k) if i >= 0 else ''}"
        )

    # Stationary (0,0) vs moving check on the top 4 candidates
    cube = load_and_align_sequence(
        manifest_csv,
        crop_box=(100, 3994, 50, 1996),
        template_mode="split_half",
    )
    psf = gaussian_psf(cube.fwhm_pix, 15)
    psi, phi, valid = compute_matched_filter_maps(cube.images, cube.variances, psf)
    snr_stat, _, _, _, _ = _shift_stack_single_velocity_numpy(
        psi, phi, valid, cube.times_hours, 0.0, 0.0, min_valid_frames=26
    )
    for _, r in df.head(4).iterrows():
        px, py = cube.ref_wcs.world_to_pixel(SkyCoord(float(r["ra_deg"]) * u.deg, float(r["dec_deg"]) * u.deg))
        ix, iy = int(round(float(px))), int(round(float(py)))
        patch = snr_stat[max(0, iy - 3) : iy + 4, max(0, ix - 3) : ix + 4]
        st_max = float(np.nanmax(patch)) if np.any(np.isfinite(patch)) else np.nan
        print(f"  {r['id']} stationary (0,0) peak S/N = {st_max:.2f} vs moving S/N = {r['snr']:.2f}")

    # Render diagnostic cutout + light curve for link21_sci_0000
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    top = df.iloc[0]
    px0, py0 = cube.ref_wcs.world_to_pixel(SkyCoord(float(top["ra_deg"]) * u.deg, float(top["dec_deg"]) * u.deg))
    px1, py1 = cube.ref_wcs.world_to_pixel(
        SkyCoord(
            (float(top["ra_deg"]) + float(top["dra_cosdec_as_hr"]) / (3600.0 * np.cos(np.deg2rad(float(top["dec_deg"]))))) * u.deg,
            (float(top["dec_deg"]) + float(top["ddec_as_hr"]) / 3600.0) * u.deg,
        )
    )
    vx, vy = float(px1 - px0), float(py1 - py0)
    st = extract_shifted_cutouts(cube.images, cube.times_hours, float(px0), float(py0), vx, vy, stamp_size=21)
    fig, axes = plt.subplots(1, 4, figsize=(11.5, 2.9), dpi=130)
    for ax, key, title in [
        (axes[0], "mean", "Mean Stack (40f)"),
        (axes[1], "median", "Median Stack (40f)"),
        (axes[2], "clipped", f"Clipped (S/N={top['clipped_snr']:.1f})"),
    ]:
        img = st[key]
        fin = img[np.isfinite(img)]
        vmin, vmax = np.percentile(fin, [5, 99]) if fin.size > 0 else (-10, 10)
        ax.imshow(img, origin="lower", cmap="gray", vmin=vmin, vmax=vmax)
        ax.axvline(10, color="cyan", lw=0.6, alpha=0.5)
        ax.axhline(10, color="cyan", lw=0.6, alpha=0.5)
        ax.set_title(title, fontsize=8.5)
        ax.set_xticks([])
        ax.set_yticks([])
    axes[3].plot(cube.times_hours, st["light_curve"], "o-", ms=2.5, lw=0.9)
    axes[3].axhline(0.0, color="gray", ls=":", lw=0.7)
    axes[3].set_title(f"39/40 pos (S/N={top['snr']:.2f}, VR~{top['est_mag_vr']:.2f})", fontsize=8.5)
    axes[3].set_xlabel("Hours from 2021-05-17 00:00 UTC", fontsize=7.5)
    fig.suptitle(f"2021-05-16 HDU 15 (S16) / {top['id']} — Archival Linking Search", fontsize=9.5)
    fig.tight_layout()
    Path("figures/link21_sci0000_verification.png").parent.mkdir(parents=True, exist_ok=True)
    fig.savefig("figures/link21_sci0000_verification.png")
    plt.close(fig)
    print("Saved figures/link21_sci0000_verification.png")


def run_gate_ab_link21(
    manifest_94_csv: Path = Path("data/linking_20210516_hdu15_94f_manifest.csv"),
    manifest_disc_csv: Path = Path("data/linking_20210516_hdu15_manifest.csv"),
    cand_csv: Path = Path("data/linking_20210516_hdu15_candidates.csv"),
    out_json: Path = Path("reports/link21_gate_ab_results.json"),
) -> dict[str, object]:
    """Run strict Gate A/B disjoint verification on 2021-05-16 HDU 15 / link21_sci_0000."""
    import json
    from astropy.io import fits
    from astropy.wcs import WCS
    from scipy.ndimage import binary_dilation

    m_all = pd.read_csv(manifest_94_csv).sort_values("mjd").reset_index(drop=True)
    m_disc = pd.read_csv(manifest_disc_csv).sort_values("mjd").reset_index(drop=True)
    disc_stems = set(m_disc["exp_stem"].astype(str))
    mjd_anchor = float(m_disc.loc[0, "mjd"])  # 2021-05-17T00:00:29Z

    # Disjoint 3-frame template from start of night (23:18-23:23 UTC)
    m_tmpl = m_all.iloc[:3].reset_index(drop=True)
    tmpl_stems = set(m_tmpl["exp_stem"].astype(str))
    # Disjoint held-out science frames after discovery window (01:40-03:09 UTC, >=1.6 hr from template)
    m_ho = m_all[(~m_all["exp_stem"].astype(str).isin(disc_stems | tmpl_stems)) & (m_all["mjd"] > m_disc["mjd"].max())].reset_index(drop=True)

    y0, y1, x0, x1 = 100, 3994, 50, 1996
    h, w = y1 - y0, x1 - x0
    w_ref_full = WCS(fits.getheader(m_disc.loc[0, "sci_path"], 1))
    w_crop = w_ref_full.slice((slice(y0, y1), slice(x0, x1)))

    s_tmpl, _ = _load_aligned_hdu_crop(m_tmpl, 1, w_ref_full, y0, y1, x0, x1)
    med_tmpl = np.nanmedian(s_tmpl, axis=0)
    bg_med = float(np.nanmedian(med_tmpl))
    bg_mad = float(1.4826 * np.nanmedian(np.abs(med_tmpl - bg_med)))
    star_mask = binary_dilation(np.isfinite(med_tmpl) & (np.abs(med_tmpl - bg_med) > 5.0 * bg_mad), iterations=4)
    eff_area_deg2 = float(np.sum(~star_mask) * (0.263 / 3600.0) ** 2)

    s_ho, w_ho = _load_aligned_hdu_crop(m_ho, 1, w_ref_full, y0, y1, x0, x1)
    diff_ho = s_ho - med_tmpl[None, :, :]
    diff_ho[:, star_mask] = np.nan
    var_ho = np.where(np.isfinite(diff_ho) & (w_ho > 0), (1.0 / np.where(w_ho > 0, w_ho, 1.0)) * 1.449, np.nan)
    psf = gaussian_psf(4.13, 15)
    psi_ho, phi_ho, val_ho = compute_matched_filter_maps(diff_ho, var_ho, psf)

    top = pd.read_csv(cand_csv).iloc[0]
    ra0, dec0 = float(top["ra_deg"]), float(top["dec_deg"])
    dra_as, ddec_as = float(top["dra_cosdec_as_hr"]), float(top["ddec_as_hr"])
    px0, py0 = w_crop.world_to_pixel(SkyCoord(ra0 * u.deg, dec0 * u.deg))
    px1, py1 = w_crop.world_to_pixel(
        SkyCoord(
            (ra0 + dra_as / (3600.0 * np.cos(np.deg2rad(dec0)))) * u.deg,
            (dec0 + ddec_as / 3600.0) * u.deg,
        )
    )
    vx_c, vy_c = float(px1 - px0), float(py1 - py0)
    ts_ho = (m_ho["mjd"].to_numpy() - mjd_anchor) * 24.0

    # Gate B: >= 240 independent blank tracks at exact (vx_c, vy_c)
    blank_zs, blank_lobos, blank_rhos = [], [], []
    for gy in range(200, h - 200, 110):
        for gx in range(120, w - 120, 95):
            if star_mask[gy, gx]:
                continue
            st = _forced_track_stats(psi_ho, phi_ho, val_ho, ts_ho, float(gx), float(gy), vx_c, vy_c)
            if st["n_valid"] >= 25 and np.isfinite(st["z_raw"]):
                blank_zs.append(float(st["z_raw"]))
                if np.isfinite(st["min_z_lobo"]):
                    blank_lobos.append(float(st["min_z_lobo"]))
                if np.isfinite(st["lag1_rho"]):
                    blank_rhos.append(float(st["lag1_rho"]))
            if len(blank_zs) >= 260:
                break
        if len(blank_zs) >= 260:
            break

    bz = np.asarray(blank_zs, dtype=float)
    mean_z = float(np.mean(bz))
    std_z = float(np.std(bz, ddof=1))
    status_b = classify_gate_b(mean_z, std_z, len(blank_zs))
    sigma_emp = std_z if std_z > 0 else 1.0

    # Gate A on link21_sci_0000
    st_c = _forced_track_stats(psi_ho, phi_ho, val_ho, ts_ho, float(px0), float(py0), vx_c, vy_c)
    z_raw = float(st_c["z_raw"])
    z_cal = z_raw / sigma_emp
    min_lobo_cal = float(st_c["min_z_lobo"]) / sigma_emp
    status_a = classify_gate_a(z_cal, min_lobo_cal, int(st_c["n_valid"]))
    elong = compute_solar_elongation_and_bound_limits(ra0, dec0, mjd_anchor, float(top["rate_as_hr"]))

    res = {
        "gate_b": {
            "n_blank_tracks": len(blank_zs),
            "mean_z": round(mean_z, 3),
            "std_z": round(std_z, 3),
            "median_lag1_rho": round(float(np.median(blank_rhos)), 3) if blank_rhos else np.nan,
            "effective_area_deg2": round(eff_area_deg2, 5),
            "status": status_b,
        },
        "gate_a": {
            "id": "link21_sci_0000",
            "n_heldout_frames": len(m_ho),
            "n_valid_heldout": int(st_c["n_valid"]),
            "z_raw": round(z_raw, 2),
            "sigma_emp": round(sigma_emp, 3),
            "z_cal": round(z_cal, 2),
            "min_z_lobo_cal": round(min_lobo_cal, 2),
            "status": status_a,
            **elong,
        },
    }
    out_json.parent.mkdir(parents=True, exist_ok=True)
    out_json.write_text(json.dumps(res, indent=2) + "\n", encoding="utf-8")
    print("LINK21 GATE A/B:", json.dumps(res, indent=2))
    return res


if __name__ == "__main__":
    if not Path("data/archival_linking_nights.csv").exists():
        find_archival_linking_nights()
    if not Path("data/archival_linking_candidates.csv").exists():
        evaluate_bound_orbit_linking_overlap()
    if not Path("data/linking_20210516_hdu15_candidates.csv").exists():
        search_2021_linking_hdu15()
    run_gate_ab_link21()

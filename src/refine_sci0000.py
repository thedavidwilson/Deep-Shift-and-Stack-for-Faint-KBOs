"""Fine-grid multi-hour velocity refinement and sub-stack astrometry for KBO0001 (HDU2/S30)."""

from __future__ import annotations

import argparse
from pathlib import Path
import warnings

from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
import matplotlib
import numpy as np
import pandas as pd
from scipy.ndimage import affine_transform

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from src.preprocess import _fit_wcs_affine_matrix
from src.shift_stack import (
    _shift_stack_single_velocity_numpy,
    compute_matched_filter_maps,
    extract_shifted_cutouts,
    gaussian_psf,
)


def format_mpc80_line(
    designation: str,
    mjd_mid: float,
    ra_deg: float,
    dec_deg: float,
    mag: float,
    band: str = "r",
    obs_code: str = "W84",
) -> str:
    """Format a standard 80-column MPC observation line (exposure-midpoint MJD)."""
    t = Time(mjd_mid, format="mjd", scale="utc")
    y, m, d, hr, mn, sc = t.ymdhms
    day_frac = d + (hr + (mn + sc / 60.0) / 60.0) / 24.0
    date_str = f"{y:04d} {m:02d} {day_frac:09.6f}"

    ra_h = ra_deg / 15.0
    rh = int(ra_h)
    rm = int((ra_h - rh) * 60.0)
    rs = ((ra_h - rh) * 60.0 - rm) * 60.0
    ra_str = f"{rh:02d} {rm:02d} {rs:06.3f}"

    sign = "-" if dec_deg < 0 else "+"
    ad = abs(dec_deg)
    dd = int(ad)
    dm = int((ad - dd) * 60.0)
    ds = ((ad - dd) * 60.0 - dm) * 60.0
    dec_str = f"{sign}{dd:02d} {dm:02d} {ds:05.2f}"

    return f"     {designation:<7s}  C{date_str}{ra_str}{dec_str}         {mag:5.2f}{band}      {obs_code}"


def refine_kbo0001(
    manifest_path: Path = Path("data/photometric_manifest_hdu2_30f.csv"),
    out_fig: Path = Path("figures/kbo_sci0000_30frame_verification.png"),
    out_obs: Path = Path("data/mpc_KBO0001_sci0000.obs"),
    n_substacks: int = 3,
) -> None:
    """Refine velocity and measure independent sub-stack astrometry on a full-night arc."""
    warnings.filterwarnings("ignore")
    vdf = pd.read_csv("data/multiccd_kbo_verified.csv")
    row = vdf[(vdf["hdu"] == 2) & (vdf["candidate_id"] == "sci_0000")].iloc[0]

    # Reference discovery frame (2022-05-27 01:05:05 UTC)
    m_disc = pd.read_csv("data/photometric_manifest_hdu2.csv").sort_values("mjd").reset_index(drop=True)
    mjd_anchor = float(m_disc.loc[0, "mjd"])
    w27_full = WCS(fits.getheader(m_disc.loc[0, "sci_path"], 1))

    m_all = pd.read_csv(manifest_path).sort_values("mjd").reset_index(drop=True)
    m26 = pd.read_csv("data/recovery_20220525_hdu2_manifest.csv")
    m26 = m26[m26["sky_median"] < 1500].sort_values("mjd").reset_index(drop=True)

    # 180x180 box centered on KBO0001's anchor-frame position (plenty of room for 3 hr motion)
    half_box = 90
    cx_full = int(round(row["x0_pix"])) + 100
    cy_full = int(round(row["y0_pix"])) + 200
    y0, y1 = cy_full - half_box, cy_full + half_box
    x0, x1 = cx_full - half_box, cx_full + half_box
    h, w = y1 - y0, x1 - x0
    w_box = w27_full.slice((slice(y0, y1), slice(x0, x1)))

    def load_box(df: pd.DataFrame) -> tuple[np.ndarray, np.ndarray]:
        scis, wts = [], []
        for _, r in df.iterrows():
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
            mat, off = _fit_wcs_affine_matrix(w27_full, sw, h, w, y0, x0)
            sa = affine_transform(np.where(g, s - sky, 0.0), mat, offset=off, output_shape=(h, w), order=1)
            wa = affine_transform(np.where(g, wt, 0.0), mat, offset=off, output_shape=(h, w), order=0)
            ma = affine_transform(g.astype(float), mat, offset=off, output_shape=(h, w), order=0) > 0.5
            v = ma & np.isfinite(sa) & (wa > 0)
            scis.append(np.where(v, sa, np.nan))
            wts.append(np.where(v, wa, 0.0))
        return np.stack(scis, 0), np.stack(wts, 0)

    s_all, w_all = load_box(m_all)
    s26, _ = load_box(m26)
    med26 = np.nanmedian(s26, axis=0)

    diff = s_all - med26[None, :, :]
    var = np.where(w_all > 0, (1.0 / np.where(w_all > 0, w_all, 1.0)) * (1.0 + np.pi / 6.0), np.nan)
    ts = (m_all["mjd"].to_numpy() - mjd_anchor) * 24.0
    psf = gaussian_psf(3.31, 15)

    psi, phi, valid = compute_matched_filter_maps(diff, var, psf)

    # Fine velocity grid centered on 30-frame refined solution (-3.56, -11.94) pix/hr
    vx_init, vy_init = -3.56, -11.94
    vxs = np.arange(vx_init - 3.0, vx_init + 3.01, 0.25)
    vys = np.arange(vy_init - 3.0, vy_init + 3.01, 0.25)

    n_frames = len(m_all)
    min_valid = max(10, int(0.75 * n_frames))
    best_snr = -np.inf
    best_params = (half_box, half_box, vx_init, vy_init, 0.0, 0.0)
    for vx in vxs:
        for vy in vys:
            snr_m, clip_m, flux_m, _, _ = _shift_stack_single_velocity_numpy(
                psi, phi, valid, ts, float(vx), float(vy), min_valid_frames=min_valid
            )
            sub = snr_m[half_box - 6 : half_box + 7, half_box - 6 : half_box + 7]
            if not np.any(np.isfinite(sub)):
                continue
            iy, ix = np.unravel_index(int(np.nanargmax(sub)), sub.shape)
            val = float(sub[iy, ix])
            if val > best_snr:
                best_snr = val
                best_params = (
                    half_box - 6 + ix,
                    half_box - 6 + iy,
                    float(vx),
                    float(vy),
                    float(clip_m[half_box - 6 + iy, half_box - 6 + ix]),
                    float(flux_m[half_box - 6 + iy, half_box - 6 + ix]),
                )

    bx, by, bvx, bvy, bclip, bflux = best_params
    c0 = w_box.pixel_to_world(bx, by)
    c1 = w_box.pixel_to_world(bx + bvx, by + bvy)
    dra_as_hr = float((c1.ra.deg - c0.ra.deg) * np.cos(np.deg2rad(c0.dec.deg)) * 3600.0)
    ddec_as_hr = float((c1.dec.deg - c0.dec.deg) * 3600.0)
    rate_as_hr = float(np.hypot(dra_as_hr, ddec_as_hr))
    mag_est = float(31.42 - 2.5 * np.log10(max(bflux, 1e-6)))
    span_hr = float(ts[-1] - ts[0])
    total_arcsec = rate_as_hr * span_hr

    print(
        f"{n_frames}-FRAME REFINED SOLUTION (span={span_hr:.2f} hr, motion={total_arcsec:.2f}\" / {total_arcsec/0.263:.1f} px):\n"
        f"  anchor pos=({bx},{by}), v=({bvx:.2f}, {bvy:.2f}) pix/hr -> rate={rate_as_hr:.3f} arcsec/hr "
        f"(dRA*cosDec={dra_as_hr:+.3f}\"/hr, dDec={ddec_as_hr:+.3f}\"/hr)\n"
        f"  Full S/N = {best_snr:.2f} (clipped = {bclip:.2f}), est VR = {mag_est:.2f}"
    )

    edges = np.linspace(0, n_frames, n_substacks + 1, dtype=int)
    n_cols = n_substacks + 1
    fig, axes = plt.subplots(1, n_cols, figsize=(2.6 * n_cols, 2.8), dpi=130)
    mpc_lines: list[str] = []
    residuals_as: list[float] = []

    for k in range(n_substacks):
        lo, hi = int(edges[k]), int(edges[k + 1])
        snr_sub, _, _, _, _ = _shift_stack_single_velocity_numpy(
            psi[lo:hi], phi[lo:hi], valid[lo:hi], ts[lo:hi], bvx, bvy, min_valid_frames=max(4, (hi - lo) // 2)
        )
        # Measure local peak offset in 7x7 box around (bx, by) for empirical astrometric residual
        patch_snr = snr_sub[by - 3 : by + 4, bx - 3 : bx + 4]
        py_loc, px_loc = np.unravel_index(int(np.nanargmax(patch_snr)), patch_snr.shape)
        dx_res = float(px_loc - 3)
        dy_res = float(py_loc - 3)
        sub_snr = float(patch_snr[py_loc, px_loc])
        res_as = float(np.hypot(dx_res, dy_res) * 0.263)
        residuals_as.append(res_as)

        stamps_sub = extract_shifted_cutouts(
            diff[lo:hi],
            ts[lo:hi] - ts[lo],
            bx + bvx * ts[lo],
            by + bvy * ts[lo],
            bvx,
            bvy,
            stamp_size=21,
        )
        img = stamps_sub["clipped"]
        fin = img[np.isfinite(img)]
        vmin, vmax = np.percentile(fin, [5, 99]) if fin.size > 0 else (-10, 10)
        axes[k].imshow(img, origin="lower", cmap="gray", vmin=vmin, vmax=vmax)
        axes[k].axvline(10, color="cyan", lw=0.6, alpha=0.5)
        axes[k].axhline(10, color="cyan", lw=0.6, alpha=0.5)
        is_early = float(ts[hi - 1]) < 0.0
        tag = " (BLIND)" if is_early or lo >= 20 else ""
        axes[k].set_title(f"F{lo}-{hi-1}{tag}\nS/N={sub_snr:.1f}", fontsize=7.5)
        axes[k].set_xticks([])
        axes[k].set_yticks([])

        t_mid_hr = float(np.mean(ts[lo:hi]))
        mjd_mid = float(np.mean(m_all["mjd"].iloc[lo:hi])) + 120.0 / 172800.0
        sky_mid = w_box.pixel_to_world(bx + dx_res + bvx * t_mid_hr, by + dy_res + bvy * t_mid_hr)
        print(
            f"  Sub-stack F{lo:02d}-{hi-1:02d}: S/N={sub_snr:5.2f}, offset=({dx_res:+.0f},{dy_res:+.0f}) px, "
            f"MJD_mid={mjd_mid:.6f}, RA={sky_mid.ra.deg:.6f}, Dec={sky_mid.dec.deg:.6f}"
        )
        mpc_lines.append(format_mpc80_line("KBO0001", mjd_mid, sky_mid.ra.deg, sky_mid.dec.deg, mag_est))

    # Full epoch light curve
    stamps_all = extract_shifted_cutouts(
        diff, ts - ts[0], bx + bvx * ts[0], by + bvy * ts[0], bvx, bvy, stamp_size=21
    )
    lc = stamps_all["light_curve"]
    pos_count = int(np.sum(lc > 0))
    axes[-1].plot(ts, lc, "o-", ms=2.5, lw=0.9, color="#1f77b4")
    axes[-1].axhline(0.0, color="gray", ls=":", lw=0.7)
    axes[-1].axvline(0.0, color="crimson", ls="--", lw=0.8, label="01:05 UTC")
    axes[-1].set_title(f"Light Curve ({pos_count}/{n_frames} > 0)\nS/N={best_snr:.1f}, VR~{mag_est:.2f}", fontsize=7.5)
    axes[-1].set_xlabel("Hours from 01:05 UTC", fontsize=7)
    axes[-1].tick_params(labelsize=6.5)

    fig.suptitle(
        f"KBO0001 (HDU 2 / S30) — {n_frames}-Frame ({span_hr:.2f} hr) Independent-Template Verification",
        fontsize=9,
    )
    fig.tight_layout()
    out_fig.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_fig)
    plt.close(fig)

    out_obs.parent.mkdir(parents=True, exist_ok=True)
    out_obs.write_text("\n".join(mpc_lines) + "\n", encoding="utf-8")
    print(f"\nPositive epochs: {pos_count}/{n_frames} ({100*pos_count/n_frames:.1f}%)")
    print(f"Sub-stack astrometric RMS: {float(np.sqrt(np.mean(np.square(residuals_as)))):.3f} arcsec")
    print(f"Saved figure to {out_fig} and MPC astrometry to {out_obs}")


def main() -> None:
    parser = argparse.ArgumentParser(description="Refine KBO0001 across a multi-hour DECam arc.")
    parser.add_argument("--manifest", type=Path, default=Path("data/photometric_manifest_hdu2_30f.csv"))
    parser.add_argument("--out-fig", type=Path, default=Path("figures/kbo_sci0000_30frame_verification.png"))
    parser.add_argument("--out-obs", type=Path, default=Path("data/mpc_KBO0001_sci0000.obs"))
    parser.add_argument("--substacks", type=int, default=3)
    args = parser.parse_args()
    refine_kbo0001(args.manifest, args.out_fig, args.out_obs, args.substacks)


if __name__ == "__main__":
    main()

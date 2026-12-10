"""Fine-grid 30-frame velocity refinement and 3-epoch astrometry for HDU2/S30 sci_0000."""

from __future__ import annotations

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
    compute_matched_filter_maps,
    extract_shifted_cutouts,
    gaussian_psf,
    _shift_stack_single_velocity_numpy,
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


def refine_sci0000() -> None:
    """Refine velocity and check blind recovery in frames 20-29 for HDU2/S30 sci_0000."""
    warnings.filterwarnings("ignore")
    vdf = pd.read_csv("data/multiccd_kbo_verified.csv")
    row = vdf[(vdf["hdu"] == 2) & (vdf["candidate_id"] == "sci_0000")].iloc[0]

    m30 = pd.read_csv("data/photometric_manifest_hdu2_30f.csv").sort_values("mjd").reset_index(drop=True)
    m26 = pd.read_csv("data/recovery_20220525_hdu2_manifest.csv")
    m26 = m26[m26["sky_median"] < 1500].sort_values("mjd").reset_index(drop=True)

    w27_full = WCS(fits.getheader(m30.loc[0, "sci_path"], 1))
    # 120x120 box centered on sci_0000's frame-0 position
    cx_full = int(round(row["x0_pix"])) + 100
    cy_full = int(round(row["y0_pix"])) + 200
    y0, y1, x0, x1 = cy_full - 60, cy_full + 60, cx_full - 60, cx_full + 60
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

    s30, w30 = load_box(m30)
    s26, _ = load_box(m26)
    med26 = np.nanmedian(s26, axis=0)

    diff = s30 - med26[None, :, :]
    var = np.where(w30 > 0, (1.0 / np.where(w30 > 0, w30, 1.0)) * (1.0 + np.pi / 6.0), np.nan)
    ts = (m30["mjd"].to_numpy() - float(m30.loc[0, "mjd"])) * 24.0
    psf = gaussian_psf(3.31, 15)

    psi, phi, valid = compute_matched_filter_maps(diff, var, psf)

    # Fine velocity grid around initial (vx, vy) in 0.5 pix/hr steps (~0.13"/hr)
    vx0, vy0 = float(row["vx_pix_per_hr"]), float(row["vy_pix_per_hr"])
    vxs = np.arange(vx0 - 4.0, vx0 + 4.01, 0.5)
    vys = np.arange(vy0 - 4.0, vy0 + 4.01, 0.5)

    best_snr = -np.inf
    best_params = (60, 60, vx0, vy0, 0.0, 0.0)
    for vx in vxs:
        for vy in vys:
            snr_m, clip_m, flux_m, _, _ = _shift_stack_single_velocity_numpy(
                psi, phi, valid, ts, float(vx), float(vy), min_valid_frames=20
            )
            # Only search within 6 px of (60, 60)
            sub = snr_m[54:67, 54:67]
            if not np.any(np.isfinite(sub)):
                continue
            iy, ix = np.unravel_index(int(np.nanargmax(sub)), sub.shape)
            val = float(sub[iy, ix])
            if val > best_snr:
                best_snr = val
                best_params = (
                    54 + ix,
                    54 + iy,
                    float(vx),
                    float(vy),
                    float(clip_m[54 + iy, 54 + ix]),
                    float(flux_m[54 + iy, 54 + ix]),
                )

    bx, by, bvx, bvy, bclip, bflux = best_params
    c0 = w_box.pixel_to_world(bx, by)
    c1 = w_box.pixel_to_world(bx + bvx, by + bvy)
    dra_as_hr = float((c1.ra.deg - c0.ra.deg) * np.cos(np.deg2rad(c0.dec.deg)) * 3600.0)
    ddec_as_hr = float((c1.dec.deg - c0.dec.deg) * 3600.0)
    rate_as_hr = float(np.hypot(dra_as_hr, ddec_as_hr))
    mag_est = float(31.42 - 2.5 * np.log10(max(bflux, 1e-6)))

    print(
        f"30-FRAME REFINED SOLUTION (span={ts[-1]:.2f} hr, independent 2022-05-26 template):\n"
        f"  pos0=({bx},{by}), v=({bvx:.2f}, {bvy:.2f}) pix/hr -> rate={rate_as_hr:.2f} arcsec/hr "
        f"(dRA*cosDec={dra_as_hr:+.2f}\"/hr, dDec={ddec_as_hr:+.2f}\"/hr)\n"
        f"  30-frame S/N = {best_snr:.2f} (clipped = {bclip:.2f}), est VR = {mag_est:.2f}"
    )

    # Check 3 independent 10-frame sub-stacks: [0:10], [10:20], [20:30] (BLIND!)
    fig, axes = plt.subplots(1, 4, figsize=(11.5, 2.8), dpi=130)
    mpc_lines: list[str] = []
    for k, (lo, hi, label) in enumerate(
        [(0, 10, "Frames 0-9"), (10, 20, "Frames 10-19"), (20, 30, "Frames 20-29 (BLIND)")]
    ):
        snr_sub, _, flux_sub, _, _ = _shift_stack_single_velocity_numpy(
            psi[lo:hi], phi[lo:hi], valid[lo:hi], ts[lo:hi], bvx, bvy, min_valid_frames=7
        )
        # Note: _shift_stack_single_velocity_numpy aligns each frame i to ts[lo:hi] relative to t=0!
        sub_snr = float(snr_sub[by, bx])
        stamps_sub = extract_shifted_cutouts(
            diff[lo:hi], ts[lo:hi] - ts[lo], bx + bvx * ts[lo], by + bvy * ts[lo], bvx, bvy, stamp_size=21
        )
        img = stamps_sub["clipped"]
        fin = img[np.isfinite(img)]
        vmin, vmax = np.percentile(fin, [5, 99]) if fin.size > 0 else (-10, 10)
        axes[k].imshow(img, origin="lower", cmap="gray", vmin=vmin, vmax=vmax)
        axes[k].axvline(10, color="cyan", lw=0.6, alpha=0.5)
        axes[k].axhline(10, color="cyan", lw=0.6, alpha=0.5)
        axes[k].set_title(f"{label}\nS/N = {sub_snr:.2f}", fontsize=8)
        axes[k].set_xticks([])
        axes[k].set_yticks([])

        t_mid_hr = float(np.mean(ts[lo:hi]))
        # Exposure-midpoint MJD (MJD-OBS + EXPTIME / 172800)
        mjd_mid = float(np.mean(m30["mjd"].iloc[lo:hi])) + 120.0 / 172800.0
        sky_mid = w_box.pixel_to_world(bx + bvx * t_mid_hr, by + bvy * t_mid_hr)
        print(
            f"  Sub-stack {label}: S/N = {sub_snr:.2f}, MJD_mid={mjd_mid:.6f}, "
            f"RA={sky_mid.ra.deg:.6f}, Dec={sky_mid.dec.deg:.6f}"
        )
        mpc_lines.append(format_mpc80_line("KBO0001", mjd_mid, sky_mid.ra.deg, sky_mid.dec.deg, mag_est))

    # Full 30-frame epoch light curve
    stamps_all = extract_shifted_cutouts(diff, ts, float(bx), float(by), bvx, bvy, stamp_size=21)
    axes[3].plot(np.arange(len(ts)), stamps_all["light_curve"], "o-", ms=3, lw=1.0, color="#1f77b4")
    axes[3].axvline(19.5, color="crimson", ls="--", lw=1.0, label="Blind frames 20-29")
    axes[3].axhline(0.0, color="gray", ls=":", lw=0.7)
    axes[3].set_title(f"30-Frame Light Curve\nS/N={best_snr:.1f}, VR~{mag_est:.2f}", fontsize=8)
    axes[3].set_xlabel("Frame", fontsize=7)
    axes[3].legend(fontsize=6, loc="upper right")
    axes[3].tick_params(labelsize=7)

    fig.suptitle("HDU 2 / S30 / sci_0000 — 30-Frame Independent-Template Verification (2022-05-27)", fontsize=9)
    fig.tight_layout()
    out_fig = Path("figures/kbo_sci0000_30frame_verification.png")
    fig.savefig(out_fig)
    plt.close(fig)
    print(f"\nSaved 30-frame verification figure to {out_fig}")
    print("\n--- 80-Column MPC Astrometry (Exposure-Midpoint MJD, W84) ---")
    for line in mpc_lines:
        print(line)


if __name__ == "__main__":
    refine_sci0000()

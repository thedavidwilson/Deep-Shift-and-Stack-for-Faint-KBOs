"""Independent external-template and blank-sky verification for HDU 1 / S29 KBO candidates."""

from __future__ import annotations

from pathlib import Path
import warnings

from astropy.io import fits
from astropy.wcs import WCS
import matplotlib
import numpy as np
import pandas as pd
from scipy.ndimage import affine_transform
from scipy.signal import fftconvolve

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from src.preprocess import _fit_wcs_affine_matrix
from src.refine_sci0000 import format_mpc80_line
from src.shift_stack import (
    _shift_stack_single_velocity_numpy,
    compute_matched_filter_maps,
    extract_shifted_cutouts,
    gaussian_psf,
)


def verify_hdu1_candidate(
    cand_id: str,
    x0_crop: float,
    y0_crop: float,
    vx_init: float,
    vy_init: float,
    m27: pd.DataFrame,
    m26: pd.DataFrame,
    w27_full: WCS,
) -> dict[str, float | str | bool]:
    """Run 2022-05-26 blank-sky null check + 25-frame external-template recovery."""
    cx_full = int(round(x0_crop)) + 100
    cy_full = int(round(y0_crop)) + 200
    half_box = 60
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

    s27, w27_arr = load_box(m27)
    s26, w26_arr = load_box(m26)
    med26 = np.nanmedian(s26, axis=0)

    # 1. Blank-sky null check on 2022-05-26 at exact (60, 60)
    psf = gaussian_psf(3.40, 15)
    pf = psf[::-1, ::-1]
    p2f = (psf**2)[::-1, ::-1]
    psi26 = np.sum(
        [fftconvolve(np.where(np.isfinite(s26[i]), s26[i], 0.0) * w26_arr[i], pf, mode="same") for i in range(len(m26))],
        axis=0,
    )
    phi26 = np.sum([np.maximum(fftconvolve(w26_arr[i], p2f, mode="same"), 0.0) for i in range(len(m26))], axis=0)
    snr26 = np.where(phi26 > 0, psi26 / np.sqrt(np.where(phi26 > 0, phi26, 1.0)), np.nan)
    blank_sky_snr = float(snr26[half_box, half_box])
    blank_sky_max5 = float(np.nanmax(snr26[half_box - 2 : half_box + 3, half_box - 2 : half_box + 3]))

    # 2. Independent external-template 25-frame shift-and-stack (s27 - med26)
    diff = s27 - med26[None, :, :]
    var = np.where(w27_arr > 0, (1.0 / np.where(w27_arr > 0, w27_arr, 1.0)) * (1.0 + np.pi / 6.0), np.nan)
    ts = (m27["mjd"].to_numpy() - float(m27.loc[0, "mjd"])) * 24.0
    psi, phi, valid = compute_matched_filter_maps(diff, var, psf)

    vxs = np.arange(vx_init - 4.0, vx_init + 4.01, 0.5)
    vys = np.arange(vy_init - 4.0, vy_init + 4.01, 0.5)
    best_snr = -np.inf
    best = (half_box, half_box, vx_init, vy_init, 0.0, 0.0)
    for vx in vxs:
        for vy in vys:
            snr_m, clip_m, flux_m, _, _ = _shift_stack_single_velocity_numpy(
                psi, phi, valid, ts, float(vx), float(vy), min_valid_frames=18
            )
            sub = snr_m[half_box - 5 : half_box + 6, half_box - 5 : half_box + 6]
            if not np.any(np.isfinite(sub)):
                continue
            iy, ix = np.unravel_index(int(np.nanargmax(sub)), sub.shape)
            val = float(sub[iy, ix])
            if val > best_snr:
                best_snr = val
                best = (
                    half_box - 5 + ix,
                    half_box - 5 + iy,
                    float(vx),
                    float(vy),
                    float(clip_m[half_box - 5 + iy, half_box - 5 + ix]),
                    float(flux_m[half_box - 5 + iy, half_box - 5 + ix]),
                )

    bx, by, bvx, bvy, bclip, bflux = best
    stamps = extract_shifted_cutouts(diff, ts, float(bx), float(by), bvx, bvy, stamp_size=21)
    pos_frac = float(np.mean(stamps["light_curve"] > 0))
    c0 = w_box.pixel_to_world(bx, by)
    c1 = w_box.pixel_to_world(bx + bvx, by + bvy)
    rate_as_hr = float(
        np.hypot(
            (c1.ra.deg - c0.ra.deg) * np.cos(np.deg2rad(c0.dec.deg)) * 3600.0,
            (c1.dec.deg - c0.dec.deg) * 3600.0,
        )
    )
    est_vr = float(31.42 - 2.5 * np.log10(max(bflux, 1e-6)))

    # Save diagnostic figure
    fig, axes = plt.subplots(1, 4, figsize=(11.0, 2.7), dpi=130)
    for ax, img, title in [
        (axes[0], med26[by - 10 : by + 11, bx - 10 : bx + 11], f"2022-05-26 Blank-Sky\nS/N={blank_sky_snr:.2f} (max5={blank_sky_max5:.2f})"),
        (axes[1], stamps["mean"], f"25f External-Tmpl Mean\nS/N={best_snr:.2f} (clip={bclip:.2f})"),
        (axes[2], stamps["clipped"], f"25f Clipped Stack\nrate={rate_as_hr:.2f}\"/hr, VR~{est_vr:.2f}"),
    ]:
        fin = img[np.isfinite(img)]
        vmin, vmax = np.percentile(fin, [5, 99]) if fin.size > 0 else (-10, 10)
        ax.imshow(img, origin="lower", cmap="gray", vmin=vmin, vmax=vmax)
        ax.axvline(10, color="cyan", lw=0.6, alpha=0.5)
        ax.axhline(10, color="cyan", lw=0.6, alpha=0.5)
        ax.set_title(title, fontsize=7.5)
        ax.set_xticks([])
        ax.set_yticks([])

    axes[3].plot(np.arange(len(ts)), stamps["light_curve"], "o-", ms=3, lw=1.0)
    axes[3].axhline(0.0, color="gray", ls="--", lw=0.7)
    axes[3].set_title(f"25f Epoch Flux\npos={pos_frac:.0%}", fontsize=7.5)
    axes[3].set_xlabel("Frame", fontsize=7)
    axes[3].tick_params(labelsize=7)

    fig.suptitle(f"HDU 1 / S29 / {cand_id} — Independent 2022-05-26 Template Verification", fontsize=9)
    fig.tight_layout()
    out_fig = Path(f"figures/hdu1_{cand_id}_verification.png")
    fig.savefig(out_fig)
    plt.close(fig)

    passed = (blank_sky_max5 < 2.5) and (best_snr >= 6.5) and (bclip >= 5.5) and (pos_frac >= 0.75)
    print(
        f"[{cand_id}] RA={c0.ra.deg:.6f}, Dec={c0.dec.deg:.6f} | "
        f"2022-05-26 blank-sky={blank_sky_snr:+.2f}s (max5={blank_sky_max5:+.2f}s) | "
        f"25f ext-tmpl S/N={best_snr:.2f} (clip={bclip:.2f}), pos={pos_frac:.0%}, "
        f"rate={rate_as_hr:.2f}\"/hr, VR~{est_vr:.2f} -> {'PASS' if passed else 'REJECT'} ({out_fig})"
    )
    return {
        "candidate_id": cand_id,
        "ra_deg": float(c0.ra.deg),
        "dec_deg": float(c0.dec.deg),
        "blank_sky_snr": blank_sky_snr,
        "blank_sky_max5": blank_sky_max5,
        "ext_25f_snr": best_snr,
        "ext_25f_clip_snr": bclip,
        "pos_frac": pos_frac,
        "rate_as_hr": rate_as_hr,
        "est_vr": est_vr,
        "passed": passed,
    }


def main() -> None:
    warnings.filterwarnings("ignore")
    m27 = pd.read_csv("data/photometric_manifest.csv").sort_values("mjd").reset_index(drop=True)
    m26 = pd.read_csv("data/recovery_20220525_hdu1_manifest.csv")
    m26 = m26[m26["sky_median"] < 1500].sort_values("mjd").reset_index(drop=True)
    w27_full = WCS(fits.getheader(m27.loc[0, "sci_path"], 1))

    targets = [
        ("sci_0003", 1814.0, 2429.0, -2.7189, -7.9224),
        ("sci_0005", 1653.0, 3484.0, -2.7189, -7.9224),
    ]
    rows = [verify_hdu1_candidate(cid, x, y, vx, vy, m27, m26, w27_full) for cid, x, y, vx, vy in targets]
    pd.DataFrame(rows).to_csv("data/hdu1_secondary_verification.csv", index=False)


def refine_hdu1_sci0003_71f() -> None:
    """Run full 71-frame (2.89 hr) independent-template refinement on HDU 1 / S29 / sci_0003."""
    warnings.filterwarnings("ignore")
    m_disc = pd.read_csv("data/photometric_manifest.csv").sort_values("mjd").reset_index(drop=True)
    mjd_anchor = float(m_disc.loc[0, "mjd"])
    w27_full = WCS(fits.getheader(m_disc.loc[0, "sci_path"], 1))

    m_all = pd.read_csv("data/photometric_manifest_hdu1_71f.csv").sort_values("mjd").reset_index(drop=True)
    m26 = pd.read_csv("data/recovery_20220525_hdu1_manifest.csv")
    m26 = m26[m26["sky_median"] < 1500].sort_values("mjd").reset_index(drop=True)

    half_box = 90
    cx_full = 1814 + 100
    cy_full = 2429 + 200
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
    psf = gaussian_psf(3.40, 15)
    psi, phi, valid = compute_matched_filter_maps(diff, var, psf)

    # Compare stationary (0,0) vs fine velocity grid around (-2.72, -7.92)
    snr_stat, _, _, _, _ = _shift_stack_single_velocity_numpy(psi, phi, valid, ts, 0.0, 0.0, min_valid_frames=50)
    stat_peak = float(np.nanmax(snr_stat[half_box - 6 : half_box + 7, half_box - 6 : half_box + 7]))

    vxs = np.arange(-5.5, 0.51, 0.25)
    vys = np.arange(-12.0, -4.01, 0.25)
    best_snr = -np.inf
    best = (half_box, half_box, -2.72, -7.92, 0.0, 0.0)
    for vx in vxs:
        for vy in vys:
            snr_m, clip_m, flux_m, _, _ = _shift_stack_single_velocity_numpy(
                psi, phi, valid, ts, float(vx), float(vy), min_valid_frames=50
            )
            sub = snr_m[half_box - 6 : half_box + 7, half_box - 6 : half_box + 7]
            if not np.any(np.isfinite(sub)):
                continue
            iy, ix = np.unravel_index(int(np.nanargmax(sub)), sub.shape)
            val = float(sub[iy, ix])
            if val > best_snr:
                best_snr = val
                best = (
                    half_box - 6 + ix,
                    half_box - 6 + iy,
                    float(vx),
                    float(vy),
                    float(clip_m[half_box - 6 + iy, half_box - 6 + ix]),
                    float(flux_m[half_box - 6 + iy, half_box - 6 + ix]),
                )

    bx, by, bvx, bvy, bclip, bflux = best
    c0 = w_box.pixel_to_world(bx, by)
    c1 = w_box.pixel_to_world(bx + bvx, by + bvy)
    dra_as_hr = float((c1.ra.deg - c0.ra.deg) * np.cos(np.deg2rad(c0.dec.deg)) * 3600.0)
    ddec_as_hr = float((c1.dec.deg - c0.dec.deg) * 3600.0)
    rate_as_hr = float(np.hypot(dra_as_hr, ddec_as_hr))
    mag_est = float(31.42 - 2.5 * np.log10(max(bflux, 1e-6)))
    span_hr = float(ts[-1] - ts[0])

    print(
        f"71-FRAME HDU1/S29 sci_0003 (KBO0002) SOLUTION (span={span_hr:.2f} hr, motion={rate_as_hr*span_hr:.2f}\"):\n"
        f"  STATIONARY (0,0) 71f peak S/N = {stat_peak:.2f} vs MOVING 71f peak S/N = {best_snr:.2f} (clipped={bclip:.2f})\n"
        f"  v=({bvx:.2f}, {bvy:.2f}) pix/hr -> rate={rate_as_hr:.3f}\"/hr (dRA*cosDec={dra_as_hr:+.3f}, dDec={ddec_as_hr:+.3f}), VR~{mag_est:.2f}"
    )

    n_sub = 7
    edges = np.linspace(0, len(m_all), n_sub + 1, dtype=int)
    fig, axes = plt.subplots(1, n_sub + 1, figsize=(2.6 * (n_sub + 1), 2.8), dpi=130)
    mpc_lines: list[str] = []
    residuals_as: list[float] = []
    for k in range(n_sub):
        lo, hi = int(edges[k]), int(edges[k + 1])
        snr_sub, _, _, _, _ = _shift_stack_single_velocity_numpy(
            psi[lo:hi], phi[lo:hi], valid[lo:hi], ts[lo:hi], bvx, bvy, min_valid_frames=5
        )
        patch = snr_sub[by - 3 : by + 4, bx - 3 : bx + 4]
        py_l, px_l = np.unravel_index(int(np.nanargmax(patch)), patch.shape)
        dx_r, dy_r = float(px_l - 3), float(py_l - 3)
        sub_snr = float(patch[py_l, px_l])
        residuals_as.append(float(np.hypot(dx_r, dy_r) * 0.263))

        st = extract_shifted_cutouts(
            diff[lo:hi], ts[lo:hi] - ts[lo], bx + bvx * ts[lo], by + bvy * ts[lo], bvx, bvy, stamp_size=21
        )
        img = st["clipped"]
        fin = img[np.isfinite(img)]
        vmin, vmax = np.percentile(fin, [5, 99]) if fin.size > 0 else (-10, 10)
        axes[k].imshow(img, origin="lower", cmap="gray", vmin=vmin, vmax=vmax)
        axes[k].axvline(10, color="cyan", lw=0.6, alpha=0.5)
        axes[k].axhline(10, color="cyan", lw=0.6, alpha=0.5)
        axes[k].set_title(f"F{lo}-{hi-1}\nS/N={sub_snr:.1f}", fontsize=7.5)
        axes[k].set_xticks([])
        axes[k].set_yticks([])

        t_mid_hr = float(np.mean(ts[lo:hi]))
        mjd_mid = float(np.mean(m_all["mjd"].iloc[lo:hi])) + 120.0 / 172800.0
        sky_mid = w_box.pixel_to_world(bx + dx_r + bvx * t_mid_hr, by + dy_r + bvy * t_mid_hr)
        print(
            f"  Sub-stack F{lo:02d}-{hi-1:02d}: S/N={sub_snr:5.2f}, offset=({dx_r:+.0f},{dy_r:+.0f}) px, "
            f"MJD_mid={mjd_mid:.6f}, RA={sky_mid.ra.deg:.6f}, Dec={sky_mid.dec.deg:.6f}"
        )
        mpc_lines.append(format_mpc80_line("KBO0002", mjd_mid, sky_mid.ra.deg, sky_mid.dec.deg, mag_est))

    st_all = extract_shifted_cutouts(
        diff, ts - ts[0], bx + bvx * ts[0], by + bvy * ts[0], bvx, bvy, stamp_size=21
    )
    lc = st_all["light_curve"]
    pos_c = int(np.sum(lc > 0))
    axes[-1].plot(ts, lc, "o-", ms=2.5, lw=0.9)
    axes[-1].axhline(0.0, color="gray", ls=":", lw=0.7)
    axes[-1].axvline(0.0, color="crimson", ls="--", lw=0.8)
    axes[-1].set_title(f"Light Curve ({pos_c}/71 > 0)\nS/N={best_snr:.1f}, VR~{mag_est:.2f}", fontsize=7.5)
    axes[-1].set_xlabel("Hours from 01:05 UTC", fontsize=7)
    axes[-1].tick_params(labelsize=6.5)

    fig.suptitle(f"KBO0002 (HDU 1 / S29 / sci_0003) — 71-Frame ({span_hr:.2f} hr) Verification", fontsize=9)
    fig.tight_layout()
    out_fig = Path("figures/kbo_kbo0002_71frame_verification.png")
    fig.savefig(out_fig)
    plt.close(fig)
    Path("data/mpc_KBO0002_sci0003.obs").write_text("\n".join(mpc_lines) + "\n", encoding="utf-8")
    print(f"Positive epochs: {pos_c}/71 ({100*pos_c/71:.1f}%), RMS={float(np.sqrt(np.mean(np.square(residuals_as)))):.3f}\"")


if __name__ == "__main__":
    refine_hdu1_sci0003_71f()

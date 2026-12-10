"""Different-night blank-sky null check and cross-night template recovery for HDU2/S30 sci_0000."""

from __future__ import annotations

from pathlib import Path
import warnings

from astropy.coordinates import SkyCoord
from astropy.io import fits
import astropy.units as u
from astropy.wcs import WCS
import matplotlib
import numpy as np
import pandas as pd
from scipy.ndimage import affine_transform, binary_dilation
from scipy.signal import fftconvolve

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from src.preprocess import _fit_wcs_affine_matrix
from src.shift_stack import gaussian_psf


def verify_hdu2_sci0000() -> None:
    """Verify HDU 2 / S30 / sci_0000 with cross-night static subtraction on 2022-05-26 & 2022-05-27."""
    warnings.filterwarnings("ignore")
    vdf = pd.read_csv("data/multiccd_kbo_verified.csv")
    row = vdf[(vdf["hdu"] == 2) & (vdf["candidate_id"] == "sci_0000")].iloc[0]

    m27 = pd.read_csv("data/photometric_manifest_hdu2.csv").sort_values("mjd").reset_index(drop=True)
    mjd27 = float(m27.loc[0, "mjd"])
    w27_full = WCS(fits.getheader(m27.loc[0, "sci_path"], 1))
    y0, y1, x0, x1 = 200, 3900, 100, 1950
    h, w = y1 - y0, x1 - x0
    w27 = w27_full.slice((slice(y0, y1), slice(x0, x1)))

    c0 = w27.pixel_to_world(row["x0_pix"], row["y0_pix"])
    c1 = w27.pixel_to_world(
        row["x0_pix"] + row["vx_pix_per_hr"], row["y0_pix"] + row["vy_pix_per_hr"]
    )
    dra_hr = float(c1.ra.deg - c0.ra.deg)
    ddec_hr = float(c1.dec.deg - c0.dec.deg)

    m26 = pd.read_csv("data/recovery_20220525_hdu2_manifest.csv")
    m26 = m26[m26["sky_median"] < 1500].sort_values("mjd").reset_index(drop=True)
    mjd26 = float(m26["mjd"].mean())
    dt_hr = (mjd26 - mjd27) * 24.0
    c_pred = SkyCoord(
        ra=(c0.ra.deg + dra_hr * dt_hr) * u.deg,
        dec=(c0.dec.deg + ddec_hr * dt_hr) * u.deg,
        frame="icrs",
    )
    px_pred, py_pred = w27.world_to_pixel(c_pred)
    print(
        f"sci_0000 on 2022-05-27 (MJD {mjd27:.4f}): RA={c0.ra.deg:.6f}, Dec={c0.dec.deg:.6f}\n"
        f"Predicted on 2022-05-26 (dt={dt_hr:.2f} hr): RA={c_pred.ra.deg:.6f}, Dec={c_pred.dec.deg:.6f} "
        f"(pix={float(px_pred):.1f}, {float(py_pred):.1f})"
    )

    # Align all 20 frames of 2022-05-27 and 3 dark frames of 2022-05-26 onto w27 grid
    def align_manifest(df: pd.DataFrame) -> tuple[np.ndarray, np.ndarray]:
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
            good = np.isfinite(s) & np.isfinite(wt) & (wt > 0) & (dq == 0)
            sky = float(np.median(s[good]))
            s_clean = np.where(good, s - sky, 0.0)
            w_clean = np.where(good, wt, 0.0)
            mat, off = _fit_wcs_affine_matrix(w27_full, sw, h, w, y0, x0)
            sa = affine_transform(s_clean, mat, offset=off, output_shape=(h, w), order=1)
            wa = affine_transform(w_clean, mat, offset=off, output_shape=(h, w), order=0)
            ma = affine_transform(good.astype(float), mat, offset=off, output_shape=(h, w), order=0) > 0.5
            valid = ma & np.isfinite(sa) & (wa > 0)
            scis.append(np.where(valid, sa, np.nan))
            wts.append(np.where(valid, wa, 0.0))
        return np.stack(scis, 0), np.stack(wts, 0)

    sci27, wt27 = align_manifest(m27)
    sci26, wt26 = align_manifest(m26)

    med27 = np.nanmedian(sci27, axis=0)
    med26 = np.nanmedian(sci26, axis=0)

    # Mask static bright stars using med27
    bg_mad = float(1.4826 * np.nanmedian(np.abs(med27 - np.nanmedian(med27))))
    star_mask = binary_dilation(np.isfinite(med27) & (np.abs(med27) > 5.0 * bg_mad), iterations=5)

    # Cross-night difference on 2022-05-26: sci26 - med27 (removes all stationary stars!)
    diff26 = sci26 - med27[None, :, :]
    diff26[:, star_mask] = np.nan
    wt26_masked = np.where(np.isfinite(diff26), wt26 / (1.0 + np.pi / (2.0 * len(m27))), 0.0)
    diff26_zero = np.where(np.isfinite(diff26), diff26, 0.0)

    psf = gaussian_psf(3.4, 15)
    psf_f = psf[::-1, ::-1]
    psf2_f = (psf**2)[::-1, ::-1]

    # Matched-filter coadd of the 3 dark 2022-05-26 frames (object moves <0.4 px over 5 min)
    psi26 = np.sum([fftconvolve(diff26_zero[i] * wt26_masked[i], psf_f, mode="same") for i in range(len(m26))], axis=0)
    phi26 = np.sum([np.maximum(fftconvolve(wt26_masked[i], psf2_f, mode="same"), 0.0) for i in range(len(m26))], axis=0)
    snr26 = np.where(phi26 > 0, psi26 / np.sqrt(np.where(phi26 > 0, phi26, 1.0)), np.nan)

    ix0, iy0 = int(round(row["x0_pix"])), int(round(row["y0_pix"]))
    ixp, iyp = int(round(float(px_pred))), int(round(float(py_pred)))

    print(
        f"CROSS-NIGHT BLANK-SKY CHECK at 2022-05-27 pos ({ix0},{iy0}) on 2022-05-26: "
        f"S/N = {snr26[iy0, ix0]:.2f} sigma"
    )

    # Search +/- 80 pix (+/- 21 arcsec) around linear prediction on star-subtracted 2022-05-26
    rad = 80
    sub = snr26[iyp - rad : iyp + rad + 1, ixp - rad : ixp + rad + 1]
    if np.any(np.isfinite(sub)):
        by, bx = np.unravel_index(int(np.nanargmax(sub)), sub.shape)
        peak_snr = float(sub[by, bx])
        dx_px, dy_px = bx - rad, by - rad
        peak_world = w27.pixel_to_world(ixp + dx_px, iyp + dy_px)
        print(
            f"CROSS-NIGHT RECOVERY on 2022-05-26 (+/-21 arcsec of linear pred): "
            f"peak S/N = {peak_snr:.2f} sigma at offset dx={dx_px:+d} px ({dx_px * 0.263:+.1f}\"), "
            f"dy={dy_px:+d} px ({dy_px * 0.263:+.1f}\") -> RA={peak_world.ra.deg:.6f}, Dec={peak_world.dec.deg:.6f}"
        )

        # Save side-by-side verification figure
        fig, axes = plt.subplots(1, 3, figsize=(9.5, 3.0), dpi=130)
        p_null = med26[iy0 - 15 : iy0 + 16, ix0 - 15 : ix0 + 16]
        p_disc = med27[iy0 - 15 : iy0 + 16, ix0 - 15 : ix0 + 16]
        p_rec = np.nanmean(diff26, axis=0)[
            iyp + dy_px - 15 : iyp + dy_px + 16, ixp + dx_px - 15 : ixp + dx_px + 16
        ]
        for ax, img, title in [
            (axes[0], p_null, f"2022-05-26 Blank-Sky @ pos0\n(S/N={snr26[iy0, ix0]:.2f})"),
            (axes[1], p_disc, "2022-05-27 Static Med @ pos0\n(moving source smeared)"),
            (axes[2], p_rec, f"2022-05-26 Recovery @ pred\n(peak S/N={peak_snr:.2f}, dx={dx_px}, dy={dy_px})"),
        ]:
            fin = img[np.isfinite(img)]
            vmin, vmax = np.percentile(fin, [5, 99]) if fin.size > 0 else (-10, 10)
            ax.imshow(img, origin="lower", cmap="gray", vmin=vmin, vmax=vmax)
            ax.axvline(15, color="cyan", lw=0.6, alpha=0.5)
            ax.axhline(15, color="cyan", lw=0.6, alpha=0.5)
            ax.set_title(title, fontsize=8)
            ax.set_xticks([])
            ax.set_yticks([])
        fig.suptitle("HDU 2 / S30 / sci_0000 Cross-Night Verification (2022-05-26 vs 2022-05-27)", fontsize=9)
        fig.tight_layout()
        out_fig = Path("figures/kbo_sci0000_second_night_verification.png")
        fig.savefig(out_fig)
        plt.close(fig)
        print(f"Saved verification figure to {out_fig}")


def check_refined_71f_previous_night() -> None:
    """Check 2022-05-26 dark frames at the exact 71-frame refined KBO0001 prediction."""
    warnings.filterwarnings("ignore")
    # Refined 71-frame solution at MJD 59726.053657
    mjd0 = 59726.053657
    ra0, dec0 = 214.868638, -12.445213
    dra_hr = -3.070 / (3600.0 * np.cos(np.deg2rad(dec0)))
    ddec_hr = 0.948 / 3600.0

    m26 = pd.read_csv("data/recovery_20220525_hdu2_manifest.csv")
    m26 = m26[m26["sky_median"] < 1500].sort_values("mjd").reset_index(drop=True)
    mjd26 = float(m26["mjd"].mean()) + 120.0 / 172800.0
    dt_hr = (mjd26 - mjd0) * 24.0
    c_pred = SkyCoord(
        ra=(ra0 + dra_hr * dt_hr) * u.deg,
        dec=(dec0 + ddec_hr * dt_hr) * u.deg,
        frame="icrs",
    )
    print(
        f"Refined 71-frame prediction on 2022-05-26 (dt={dt_hr:.2f} hr, MJD={mjd26:.6f}): "
        f"RA={c_pred.ra.deg:.6f}, Dec={c_pred.dec.deg:.6f}"
    )

    m27 = pd.read_csv("data/photometric_manifest_hdu2.csv").sort_values("mjd").reset_index(drop=True)
    w27_full = WCS(fits.getheader(m27.loc[0, "sci_path"], 1))
    px_p, py_p = w27_full.world_to_pixel(c_pred)
    cx, cy = int(round(float(px_p))), int(round(float(py_p)))
    y0, y1, x0, x1 = cy - 40, cy + 40, cx - 40, cx + 40
    h, w = 80, 80

    def load(df: pd.DataFrame) -> tuple[np.ndarray, np.ndarray]:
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

    s27, _ = load(m27)
    s26, w26 = load(m26)
    med27 = np.nanmedian(s27, axis=0)
    bg_mad = float(1.4826 * np.nanmedian(np.abs(med27 - np.nanmedian(med27))))
    mask = binary_dilation(np.isfinite(med27) & (np.abs(med27) > 5.0 * bg_mad), iterations=4)

    diff26 = s26 - med27[None, :, :]
    diff26[:, mask] = np.nan
    w26m = np.where(np.isfinite(diff26), w26 / (1.0 + np.pi / 40.0), 0.0)

    psf = gaussian_psf(3.4, 15)
    pf = psf[::-1, ::-1]
    p2f = (psf**2)[::-1, ::-1]
    psi = np.sum(
        [fftconvolve(np.where(np.isfinite(diff26[i]), diff26[i], 0.0) * w26m[i], pf, mode="same") for i in range(len(m26))],
        axis=0,
    )
    phi = np.sum(
        [np.maximum(fftconvolve(w26m[i], p2f, mode="same"), 0.0) for i in range(len(m26))],
        axis=0,
    )
    snr = np.where(phi > 0, psi / np.sqrt(np.where(phi > 0, phi, 1.0)), np.nan)
    sub = snr[25:56, 25:56]
    iy, ix = np.unravel_index(int(np.nanargmax(sub)), sub.shape)
    print(
        f"Peak within +/-15 px (+/-4 arcsec) of exact 71-frame prediction: "
        f"S/N = {sub[iy, ix]:.2f} sigma at dx={ix - 15:+d} px, dy={iy - 15:+d} px "
        f"(masked_frac={float(np.mean(mask[25:56, 25:56])):.2f})"
    )


if __name__ == "__main__":
    check_refined_71f_previous_night()

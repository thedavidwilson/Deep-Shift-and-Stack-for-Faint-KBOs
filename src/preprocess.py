"""WCS alignment, masking, and static-sky template subtraction for DECam sequences."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
import warnings

from astropy.io import fits
from astropy.wcs import WCS
import numpy as np
import pandas as pd
from scipy.ndimage import affine_transform, binary_dilation


@dataclass(frozen=True)
class AlignedCube:
    """WCS-aligned, static-sky-subtracted exposure cube ready for shift-and-stack."""

    images: np.ndarray            # (N, H, W) background- and template-subtracted
    variances: np.ndarray         # (N, H, W) per-pixel variance (NaN where masked)
    times_hours: np.ndarray       # (N,) elapsed hours since first kept exposure
    ref_wcs: WCS                  # Reference WCS for the cropped/aligned grid
    fwhm_pix: float               # Median PSF FWHM (pixels) across kept frames
    magzero: float                # Median instrumental zero point (MAGZERO)
    kept_stems: list[str]
    dropped_stems: list[str]


def _fit_wcs_affine_matrix(
    ref_wcs: WCS,
    src_wcs: WCS,
    height: int,
    width: int,
    y_offset: int = 0,
    x_offset: int = 0,
) -> tuple[np.ndarray, np.ndarray]:
    """Fit exact 2D affine mapping from output ``(y_out, x_out)`` to source ``(y_src, x_src)``."""
    ys = np.linspace(0, height - 1, 5)
    xs = np.linspace(0, width - 1, 5)
    yy, xx = np.meshgrid(ys, xs, indexing="ij")
    y_ref = yy.ravel() + y_offset
    x_ref = xx.ravel() + x_offset

    world = ref_wcs.pixel_to_world(x_ref, y_ref)
    x_src, y_src = src_wcs.world_to_pixel(world)

    # Solve [y_src, x_src] = [y_out, x_out, 1] @ P
    design = np.column_stack([yy.ravel(), xx.ravel(), np.ones(yy.size)])
    params_y, _, _, _ = np.linalg.lstsq(design, y_src, rcond=None)
    params_x, _, _, _ = np.linalg.lstsq(design, x_src, rcond=None)

    matrix = np.array([[params_y[0], params_y[1]], [params_x[0], params_x[1]]], dtype=float)
    offset = np.array([params_y[2], params_x[2]], dtype=float)
    return matrix, offset


def subtract_static_template(
    cube_sci: np.ndarray,
    cube_var: np.ndarray,
    bright_star_sigma: float = 5.0,
    star_dilate_pix: int = 8,
    temporal_std_sigma: float = 4.5,
    template_mode: str = "split_half",
) -> tuple[np.ndarray, np.ndarray]:
    """Subtract static sky/stars and mask bright-star/variable-pixel residuals.

    When ``template_mode='split_half'`` (default), the first half of exposures
    has the second-half median subtracted and vice versa, eliminating
    self-subtraction of slow-moving KBOs over short (~0.8-1.0 hr) baselines.
    Per-pixel variances are inflated by the exact independent-median factor
    ``1 + pi / (2 * N_template)``.
    """
    n_frames = cube_sci.shape[0]
    diff_cube = np.empty_like(cube_sci, dtype=float)
    out_var = np.array(cube_var, dtype=float, copy=True)

    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        med_full = np.nanmedian(cube_sci, axis=0)

        if template_mode == "split_half" and n_frames >= 8:
            mid = n_frames // 2
            k_end = max(4, n_frames // 4)
            # Subtract opposite end-cap medians so even middle frames are separated
            # by >= half the sequence baseline from their static-sky template.
            med_start = np.nanmedian(cube_sci[:k_end], axis=0)
            med_end = np.nanmedian(cube_sci[-k_end:], axis=0)
            diff_cube[:mid] = cube_sci[:mid] - med_end[None, :, :]
            diff_cube[mid:] = cube_sci[mid:] - med_start[None, :, :]
            var_scale = 1.0 + np.pi / (2.0 * float(k_end))
            out_var *= var_scale
        elif template_mode == "full_median":
            diff_cube = cube_sci - med_full[None, :, :]
        else:
            raise ValueError(f"Unknown template_mode: {template_mode!r}")

        finite_bg = med_full[np.isfinite(med_full)]
        bg_mad = (
            float(1.4826 * np.median(np.abs(finite_bg - np.median(finite_bg))))
            if finite_bg.size > 0
            else 1.0
        )
        bright_mask = np.isfinite(med_full) & (np.abs(med_full) > bright_star_sigma * bg_mad)

        diff_std = np.nanstd(diff_cube, axis=0)
        finite_diff = diff_cube[np.isfinite(diff_cube)]
        diff_mad = (
            float(1.4826 * np.median(np.abs(finite_diff - np.median(finite_diff))))
            if finite_diff.size > 0
            else bg_mad
        )
        var_mask = np.isfinite(diff_std) & (diff_std > temporal_std_sigma * diff_mad)

        static_mask = bright_mask | var_mask
        if star_dilate_pix > 0 and np.any(static_mask):
            static_mask = binary_dilation(static_mask, iterations=star_dilate_pix)

        diff_cube[:, static_mask] = np.nan
        out_var[:, static_mask] = np.nan

        for i in range(n_frames):
            vals = diff_cube[i][np.isfinite(diff_cube[i])]
            if vals.size > 0:
                diff_cube[i] -= float(np.median(vals))

    return diff_cube, out_var


def load_and_align_sequence(
    manifest_path: Path,
    crop_box: tuple[int, int, int, int] | None = None,
    max_offset_pix: float = 400.0,
    bright_star_sigma: float = 5.0,
    star_dilate_pix: int = 8,
    temporal_std_sigma: float = 4.5,
    template_mode: str = "split_half",
) -> AlignedCube:
    """Load DECam single-CCD FITS sequence, WCS-align, mask, and subtract static sky.

    Parameters
    ----------
    manifest_path:
        Path to ``data/pilot_manifest.csv`` generated by ``src.fetch_pilot``.
    crop_box:
        Optional ``(y0, y1, x0, x1)`` sub-region in frame-0 pixel coordinates.
    max_offset_pix:
        Frames whose center WCS shift exceeds this threshold are dropped.
    bright_star_sigma:
        Static-template pixels exceeding ``bright_star_sigma * sky_mad`` are
        dilated and masked to suppress PSF-subtraction residuals.
    """
    df = pd.read_csv(manifest_path).sort_values("mjd").reset_index(drop=True)
    if df.empty:
        raise ValueError("Manifest is empty.")

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        with fits.open(df.loc[0, "sci_path"]) as hdul:
            hdu_idx = 1 if len(hdul) > 1 and hdul[1].data is not None else 0
            full_h, full_w = hdul[hdu_idx].data.shape
            ref_wcs_full = WCS(hdul[hdu_idx].header)

    if crop_box is None:
        y0, y1, x0, x1 = 0, full_h, 0, full_w
    else:
        y0, y1, x0, x1 = crop_box
    out_h, out_w = y1 - y0, x1 - x0

    # Shift reference WCS CRPIX so ref_wcs maps directly to the cropped output array
    ref_wcs = ref_wcs_full.slice((slice(y0, y1), slice(x0, x1)))
    center_world = ref_wcs_full.pixel_to_world(x0 + out_w / 2.0, y0 + out_h / 2.0)

    aligned_sci: list[np.ndarray] = []
    aligned_var: list[np.ndarray] = []
    kept_mjds: list[float] = []
    kept_fwhms: list[float] = []
    kept_zpts: list[float] = []
    kept_stems: list[str] = []
    dropped_stems: list[str] = []

    for _, row in df.iterrows():
        stem = str(row["exp_stem"])
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            with fits.open(row["sci_path"]) as hdul:
                hdr0 = hdul[0].header
                hdu_idx = 1 if len(hdul) > 1 and hdul[1].data is not None else 0
                hdr = hdul[hdu_idx].header
                sci_raw = np.asarray(hdul[hdu_idx].data, dtype=float)
                src_wcs = WCS(hdr)

            cx, cy = src_wcs.world_to_pixel(center_world)
            shift_pix = float(np.hypot(cx - (x0 + out_w / 2.0), cy - (y0 + out_h / 2.0)))
            if shift_pix > max_offset_pix:
                dropped_stems.append(stem)
                continue

            with fits.open(row["wt_path"]) as hdul:
                wt_idx = 1 if len(hdul) > 1 and hdul[1].data is not None else 0
                wt_raw = np.asarray(hdul[wt_idx].data, dtype=float)

            with fits.open(row["dq_path"]) as hdul:
                dq_idx = 1 if len(hdul) > 1 and hdul[1].data is not None else 0
                dq_raw = np.asarray(hdul[dq_idx].data, dtype=int)

        # Mask bad pixels before resampling
        good_raw = np.isfinite(sci_raw) & np.isfinite(wt_raw) & (wt_raw > 0.0) & (dq_raw == 0)
        sky_med = float(np.median(sci_raw[good_raw])) if np.any(good_raw) else 0.0
        sci_sub = np.where(good_raw, sci_raw - sky_med, 0.0)
        wt_clean = np.where(good_raw, wt_raw, 0.0)

        mat, off = _fit_wcs_affine_matrix(ref_wcs_full, src_wcs, out_h, out_w, y0, x0)
        sci_al = affine_transform(sci_sub, mat, offset=off, output_shape=(out_h, out_w), order=1, mode="constant", cval=0.0)
        wt_al = affine_transform(wt_clean, mat, offset=off, output_shape=(out_h, out_w), order=0, mode="constant", cval=0.0)
        mask_al = affine_transform(good_raw.astype(float), mat, offset=off, output_shape=(out_h, out_w), order=0, mode="constant", cval=0.0) > 0.5

        valid = mask_al & np.isfinite(sci_al) & (wt_al > 0.0)
        var_al = np.where(valid, 1.0 / np.where(valid, wt_al, 1.0), np.nan)
        sci_al = np.where(valid, sci_al, np.nan)

        aligned_sci.append(sci_al)
        aligned_var.append(var_al)
        kept_mjds.append(float(row["mjd"]))
        if "FWHM" in hdr:
            kept_fwhms.append(float(hdr["FWHM"]))
        if "MAGZERO" in hdr0:
            kept_zpts.append(float(hdr0["MAGZERO"]))
        kept_stems.append(stem)

    if len(aligned_sci) < 3:
        raise RuntimeError(f"Only {len(aligned_sci)} overlapping frames remained after WCS filtering.")

    cube_sci = np.stack(aligned_sci, axis=0)
    cube_var = np.stack(aligned_var, axis=0)

    diff_cube, cube_var = subtract_static_template(
        cube_sci,
        cube_var,
        bright_star_sigma=bright_star_sigma,
        star_dilate_pix=star_dilate_pix,
        temporal_std_sigma=temporal_std_sigma,
        template_mode=template_mode,
    )

    times_hours = (np.asarray(kept_mjds, dtype=float) - kept_mjds[0]) * 24.0
    fwhm_med = float(np.median(kept_fwhms)) if kept_fwhms else 4.0
    magzero_med = float(np.median(kept_zpts)) if kept_zpts else float("nan")

    return AlignedCube(
        images=diff_cube,
        variances=cube_var,
        times_hours=times_hours,
        ref_wcs=ref_wcs,
        fwhm_pix=fwhm_med,
        magzero=magzero_med,
        kept_stems=kept_stems,
        dropped_stems=dropped_stems,
    )

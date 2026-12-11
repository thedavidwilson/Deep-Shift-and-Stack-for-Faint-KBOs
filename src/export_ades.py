"""Export verified shift-and-stack KBO astrometry to MPC ADES PSV format.

Follows the IAU Minor Planet Center ADES (Astrometry Data Exchange Standard)
Pipe-Separated Values (PSV) specification:
https://minorplanetcenter.net/iau/info/ADES.html
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
import textwrap
from typing import Sequence

from astropy.time import Time


@dataclass(frozen=True)
class AdesObservation:
    """Single stacked-image astrometric observation for MPC ADES PSV output."""

    trk_sub: str
    obs_time_mjd_mid: float
    ra_deg: float
    dec_deg: float
    rms_ra_arcsec: float
    rms_dec_arcsec: float
    mag: float
    rms_mag: float
    band: str = "w"       # MPC ADES wide optical band code (appropriate for DECam VR)
    stn: str = "W84"      # CTIO Blanco 4 m / DECam
    mode: str = "CCD"     # CCD imaging (note 'K' indicates stacked shift-and-stack)
    ast_cat: str = "Gaia2"
    phot_cat: str = "Gaia2"
    notes: str = "K"      # Stacked / synthetic-tracked shift-and-stack note


def mjd_to_ades_isot(mjd_utc: float) -> str:
    """Convert exposure-midpoint MJD (UTC) to ISO-8601 UTC timestamp with 1e-6 d precision."""
    t = Time(float(mjd_utc), format="mjd", scale="utc")
    return f"{t.isot[:22]}Z"


def build_ades_psv(
    observations: Sequence[AdesObservation],
    observer_name: str = "D. Wilson",
    measurer_name: str = "D. Wilson",
    telescope_design: str = "Reflector",
    telescope_aperture_m: float = 4.0,
    telescope_detector: str = "CCD",
    comment: str | None = None,
) -> str:
    """Render a valid MPC ADES PSV document (no personal contact emails included)."""
    if not observations:
        raise ValueError("observations must contain at least one entry.")

    stn = observations[0].stn
    lines: list[str] = [
        "# version=2022",
        "# observatory",
        f"! mpcCode {stn}",
        "# submitter",
        f"! name {observer_name}",
        "# observers",
        f"! name {observer_name}",
        "# measurers",
        f"! name {measurer_name}",
        "# telescope",
        f"! design {telescope_design}",
        f"! aperture {telescope_aperture_m:.1f}",
        f"! detector {telescope_detector}",
        "# software",
        "! astrometry deep-kbo-shift-stack 0.1.0",
    ]
    if comment:
        lines.append("# comment")
        for wrapped in textwrap.wrap(comment, width=90):
            lines.append(f"! line {wrapped}")

    header = (
        "permID |provID |trkSub  |mode|stn|obsTime                |"
        "ra         |dec        |rmsRA|rmsDec|astCat|mag  |rmsMag|band|photCat|notes"
    )
    lines.append(header)

    for obs in observations:
        isot = mjd_to_ades_isot(obs.obs_time_mjd_mid)
        row = (
            f"       |       |{obs.trk_sub:<8s}|{obs.mode:<4s}|{obs.stn:<3s}|{isot:<23s}|"
            f"{obs.ra_deg:11.6f}|{obs.dec_deg:+11.6f}|{obs.rms_ra_arcsec:5.2f}|{obs.rms_dec_arcsec:6.2f}|"
            f"{obs.ast_cat:<6s}|{obs.mag:5.2f}|{obs.rms_mag:6.2f}|{obs.band:<4s}|{obs.phot_cat:<7s}|{obs.notes}"
        )
        lines.append(row)

    return "\n".join(lines) + "\n"


def export_kbo0001_ades(out_path: Path = Path("data/KBO0001_W84.psv")) -> Path:
    """Export the 7-epoch 71-frame verified KBO0001 measurements to MPC ADES PSV."""
    epochs = [
        (59725.984917, 214.870079, -12.445575),
        (59726.002060, 214.869644, -12.445612),
        (59726.019259, 214.869358, -12.445504),
        (59726.036452, 214.868998, -12.445322),
        (59726.053657, 214.868638, -12.445213),
        (59726.070868, 214.868277, -12.445104),
        (59726.088909, 214.867899, -12.444990),
    ]
    obs_list = [
        AdesObservation(
            trk_sub="KBO0001",
            obs_time_mjd_mid=mjd,
            ra_deg=ra,
            dec_deg=dec,
            rms_ra_arcsec=0.20,
            rms_dec_arcsec=0.20,
            mag=25.92,
            rms_mag=0.15,
            band="w",
            stn="W84",
            mode="CCD",
            ast_cat="Gaia2",
            phot_cat="Gaia2",
            notes="K",
        )
        for mjd, ra, dec in epochs
    ]
    psv = build_ades_psv(
        obs_list,
        comment=(
            "7-epoch 10-frame sub-stacks from 71 consecutive 120s DECam VR exposures "
            "(NOIRLab 2019A-0337, HDU 2 / S30, 2.89 hr arc, S/N=14.40, independent 2022-05-26 template)."
        ),
    )
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(psv, encoding="utf-8")
    return out_path


def export_kbo0002_ades(out_path: Path = Path("data/KBO0002_W84.psv")) -> Path:
    """Export the 7-epoch 71-frame verified KBO0002 measurements to MPC ADES PSV."""
    epochs = [
        (59725.984917, 214.684206, -12.458770),
        (59726.002060, 214.684169, -12.458710),
        (59726.019259, 214.683907, -12.458649),
        (59726.036452, 214.683720, -12.458515),
        (59726.053657, 214.683233, -12.458527),
        (59726.070868, 214.683046, -12.458393),
        (59726.088909, 214.682770, -12.458402),
    ]
    obs_list = [
        AdesObservation(
            trk_sub="KBO0002",
            obs_time_mjd_mid=mjd,
            ra_deg=ra,
            dec_deg=dec,
            rms_ra_arcsec=0.40,
            rms_dec_arcsec=0.40,
            mag=25.83,
            rms_mag=0.15,
            band="w",
            stn="W84",
            mode="CCD",
            ast_cat="Gaia2",
            phot_cat="Gaia2",
            notes="K",
        )
        for mjd, ra, dec in epochs
    ]
    psv = build_ades_psv(
        obs_list,
        comment=(
            "7-epoch 10-frame sub-stacks from 71 consecutive 120s DECam VR exposures "
            "(NOIRLab 2019A-0337, HDU 1 / S29, 2.89 hr arc, S/N=13.23, independent 2022-05-26 template)."
        ),
    )
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(psv, encoding="utf-8")
    return out_path


def export_kbo0003_ades(out_path: Path = Path("data/KBO0003_W84.psv")) -> Path:
    """Export the 7-epoch 71-frame verified KBO0003 measurements to MPC ADES PSV."""
    epochs = [
        (59725.984222, 215.543833, -12.578304),
        (59726.001366, 215.543592, -12.578272),
        (59726.018565, 215.543064, -12.578432),
        (59726.035757, 215.543002, -12.578013),
        (59726.052962, 215.542727, -12.577934),
        (59726.070174, 215.542434, -12.577806),
        (59726.088214, 215.542127, -12.577748),
    ]
    obs_list = [
        AdesObservation(
            trk_sub="KBO0003",
            obs_time_mjd_mid=mjd,
            ra_deg=ra,
            dec_deg=dec,
            rms_ra_arcsec=0.27,
            rms_dec_arcsec=0.38,
            mag=25.86,
            rms_mag=0.15,
            band="w",
            stn="W84",
            mode="CCD",
            ast_cat="Gaia2",
            phot_cat="Gaia2",
            notes="K",
        )
        for mjd, ra, dec in epochs
    ]
    psv = build_ades_psv(
        obs_list,
        comment=(
            "7-epoch 10-frame sub-stacks from 71 consecutive 120s DECam VR exposures "
            "(NOIRLab 2019A-0337, HDU 7 / S28, 2.89 hr arc, S/N=15.52, independent 2022-05-25 template)."
        ),
    )
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(psv, encoding="utf-8")
    return out_path


if __name__ == "__main__":
    p1 = export_kbo0001_ades()
    p2 = export_kbo0002_ades()
    p3 = export_kbo0003_ades()
    print(f"Wrote MPC ADES PSV files to {p1}, {p2}, and {p3}")

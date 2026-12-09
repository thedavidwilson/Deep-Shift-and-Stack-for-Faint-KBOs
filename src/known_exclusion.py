"""Exclusion registry for recent uncataloged / newly submitted DECam TNO discoveries.

Prevents rediscovering newly announced outer Solar System objects that may not
yet appear in standard MPC/JPL SBDB snapshots, including:
- ``DISC1`` (rpinho/planet-hunt, MPC submission 2026-12-09T11:25:05.381_0000COM0)
- ``2026 GM21`` / ``DISC4`` (rpinho/planet-hunt, MPC submission 2026-12-09T11:25:26.692_0000COM1)
"""

from __future__ import annotations

from dataclasses import dataclass

import astropy.units as u
from astropy.coordinates import SkyCoord
import numpy as np


@dataclass(frozen=True)
class CommunityDiscoveryRecord:
    """Reference ephemeris anchor for a recent community TNO discovery."""

    name: str
    source_repo: str
    mpc_submission_id: str
    anchor_mjd: float
    anchor_ra_deg: float
    anchor_dec_deg: float
    dra_deg_per_yr: float
    ddec_deg_per_yr: float
    semi_major_axis_au: float
    inclination_deg: float
    safety_radius_deg: float = 3.0


# Anchored directly to the published 80-column MPC astrometry in
# https://github.com/rpinho/planet-hunt/tree/decam-tno-disc1/decam-tno-disc1
RECENT_COMMUNITY_DISCOVERIES: tuple[CommunityDiscoveryRecord, ...] = (
    CommunityDiscoveryRecord(
        name="rpinho_DISC1",
        source_repo="https://github.com/rpinho/planet-hunt/tree/decam-tno-disc1/decam-tno-disc1",
        mpc_submission_id="2026-12-09T11:25:05.381_0000COM0",
        # 2018-04-15.344 (MJD 58223.344): RA=13h30m56.811s (202.7367 deg), Dec=-42d55m10.88s (-42.9197 deg)
        # 2015-06-08.134 (MJD 57181.134): RA=12h55m38.910s (193.9121 deg), Dec=-35d22m40.43s (-35.3779 deg)
        anchor_mjd=58223.344146,
        anchor_ra_deg=202.73671,
        anchor_dec_deg=-42.91969,
        dra_deg_per_yr=(202.73671 - 193.91213) / ((58223.344146 - 57181.134112) / 365.25),
        ddec_deg_per_yr=(-42.91969 - (-35.37790)) / ((58223.344146 - 57181.134112) / 365.25),
        semi_major_axis_au=72.087,
        inclination_deg=36.935,
        safety_radius_deg=5.0,
    ),
    CommunityDiscoveryRecord(
        name="rpinho_DISC4_2026GM21",
        source_repo="https://github.com/rpinho/planet-hunt/tree/decam-tno-disc1/decam-tno-disc1",
        mpc_submission_id="2026-12-09T11:25:26.692_0000COM1",
        # 2021-03-03.084 (MJD 59276.084): RA=10h12m23.192s (153.0966 deg), Dec=-09d07m03.84s (-9.1177 deg)
        # 2015-02-17.055 (MJD 57070.055): RA=09h29m27.029s (142.3626 deg), Dec=-04d38m39.18s (-4.6442 deg)
        anchor_mjd=59276.083914,
        anchor_ra_deg=153.09663,
        anchor_dec_deg=-9.11773,
        dra_deg_per_yr=(153.09663 - 142.36262) / ((59276.083914 - 57070.054589) / 365.25),
        ddec_deg_per_yr=(-9.11773 - (-4.64422)) / ((59276.083914 - 57070.054589) / 365.25),
        semi_major_axis_au=45.537,
        inclination_deg=18.328,
        safety_radius_deg=5.0,
    ),
)


# Programs already exhaustively searched for moving Solar System objects by
# recent community releases (avoid rediscovering their published/announced sets).
EXCLUDED_ARCHIVE_PROGRAMS: dict[tuple[str, str], str] = {
    (
        "ROMAN",
        "1083",
    ): (
        "NASA Roman Space Telescope WFI Program 1083 (18 IR detectors, 13.77 hr): "
        "128 uncataloged moving Solar System objects including 30 TNO candidates up to 68 AU "
        "announced by Ricardo Pinho (https://x.com/rpinho_sci/status/2130747149994373476)."
    ),
}


def is_program_excluded(mission: str, program_id: str) -> str | None:
    """Return exclusion reason if ``(mission, program_id)`` is already claimed, else None."""
    key = (mission.strip().upper(), str(program_id).strip())
    return EXCLUDED_ARCHIVE_PROGRAMS.get(key)


def predicted_sky_coord(record: CommunityDiscoveryRecord, mjd: float) -> SkyCoord:
    """Linearly propagate a community discovery's sky position to ``mjd`` for exclusion."""
    dt_yr = (float(mjd) - record.anchor_mjd) / 365.25
    ra = (record.anchor_ra_deg + record.dra_deg_per_yr * dt_yr) % 360.0
    dec = float(np.clip(record.anchor_dec_deg + record.ddec_deg_per_yr * dt_yr, -90.0, 90.0))
    return SkyCoord(ra=ra * u.deg, dec=dec * u.deg, frame="icrs")


def check_community_exclusions(
    ra_deg: float,
    dec_deg: float,
    mjd: float,
    records: tuple[CommunityDiscoveryRecord, ...] = RECENT_COMMUNITY_DISCOVERIES,
) -> list[dict[str, float | str]]:
    """Return any recent community discoveries within their safety cone of ``(ra_deg, dec_deg, mjd)``."""
    target = SkyCoord(ra=float(ra_deg) * u.deg, dec=float(dec_deg) * u.deg, frame="icrs")
    hits: list[dict[str, float | str]] = []
    for rec in records:
        pred = predicted_sky_coord(rec, mjd)
        sep_deg = float(target.separation(pred).to_value(u.deg))
        if sep_deg <= rec.safety_radius_deg:
            hits.append(
                {
                    "name": rec.name,
                    "mpc_submission_id": rec.mpc_submission_id,
                    "separation_deg": sep_deg,
                    "predicted_ra_deg": float(pred.ra.deg),
                    "predicted_dec_deg": float(pred.dec.deg),
                }
            )
    return hits

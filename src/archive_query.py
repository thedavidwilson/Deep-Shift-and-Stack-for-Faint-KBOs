"""Public archive query builders and exposure-sequence selectors for DECam and JWST."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import astropy.units as u
from astropy.coordinates import GeocentricTrueEcliptic, SkyCoord
import numpy as np
import pandas as pd


@dataclass(frozen=True)
class FieldSequenceConfig:
    """Selection thresholds for shift-and-stack exposure sequences."""

    min_exposures: int = 15
    max_exposures: int = 40
    max_gap_hours: float = 1.0
    max_span_hours: float = 6.0
    max_abs_ecliptic_lat_deg: float = 15.0
    pointing_radius_arcmin: float = 3.0


def compute_ecliptic_latitude_deg(
    ra_deg: np.ndarray | float,
    dec_deg: np.ndarray | float,
) -> np.ndarray:
    """Convert ICRS (RA, Dec) in degrees to Geocentric True Ecliptic latitude (deg)."""
    ra_arr = np.asarray(ra_deg, dtype=float)
    dec_arr = np.asarray(dec_deg, dtype=float)
    coords = SkyCoord(ra=ra_arr * u.deg, dec=dec_arr * u.deg, frame="icrs")
    ecl = coords.transform_to(GeocentricTrueEcliptic())
    return np.asarray(ecl.lat.to_value(u.deg), dtype=float)


def build_noirlab_decam_adql(
    ra_min_deg: float,
    ra_max_deg: float,
    dec_min_deg: float,
    dec_max_deg: float,
    min_exptime_s: float = 60.0,
    bandpass: str = "r",
    mjd_min: float | None = None,
    mjd_max: float | None = None,
    limit: int = 5000,
) -> str:
    """Build an ADQL query for public NOIRLab Astro Data Archive DECam exposures.

    Targets calibrated single-epoch DECam images (``instcal`` / ``ooi``) from
    ``ivoa.obscore`` so consecutive multi-hour sequences can be grouped locally.
    """
    clauses = [
        "instrument_name = 'DECam'",
        "dataproduct_type = 'image'",
        "calib_level >= 2",
        f"s_ra BETWEEN {ra_min_deg:.6f} AND {ra_max_deg:.6f}",
        f"s_dec BETWEEN {dec_min_deg:.6f} AND {dec_max_deg:.6f}",
        f"t_exptime >= {min_exptime_s:.1f}",
        f"em_bandpass = '{bandpass}'",
        "obs_release_date <= CURRENT_TIMESTAMP",
    ]
    if mjd_min is not None:
        clauses.append(f"t_min >= {mjd_min:.6f}")
    if mjd_max is not None:
        clauses.append(f"t_min <= {mjd_max:.6f}")

    where_sql = "\n  AND ".join(clauses)
    return (
        f"SELECT TOP {int(limit)}\n"
        "  obs_id, target_name, s_ra, s_dec, t_min, t_max, t_exptime,\n"
        "  em_bandpass, access_url, obs_collection\n"
        "FROM ivoa.obscore\n"
        f"WHERE {where_sql}\n"
        "ORDER BY t_min ASC"
    )


def build_mast_jwst_criteria(
    program_name: str = "COSMOS-Web",
    filters: tuple[str, ...] = ("F115W", "F150W", "F200W", "F277W"),
    calib_level: tuple[int, ...] = (2,),
) -> dict[str, Any]:
    """Return ``astroquery.mast.Observations.query_criteria`` parameters for JWST NIRCam.

    Known public deep-field programs include COSMOS-Web (PID 1727), JADES
    (PID 1180/1210/3215), and UNCOVER (PID 2561).
    """
    proposal_ids: dict[str, list[str]] = {
        "COSMOS-Web": ["1727"],
        "JADES": ["1180", "1210", "3215"],
        "UNCOVER": ["2561"],
    }
    criteria: dict[str, Any] = {
        "obs_collection": "JWST",
        "instrument_name": "NIRCAM/IMAGE",
        "dataproduct_type": "image",
        "calib_level": list(calib_level),
        "filters": list(filters),
        "dataRights": "PUBLIC",
    }
    if program_name in proposal_ids:
        criteria["proposal_id"] = proposal_ids[program_name]
    else:
        criteria["target_name"] = program_name
    return criteria


def select_shift_stack_sequences(
    exposures: pd.DataFrame,
    config: FieldSequenceConfig | None = None,
) -> pd.DataFrame:
    """Group exposures into contiguous ecliptic shift-and-stack sequences.

    Required columns in ``exposures``: ``obs_id``, ``s_ra``, ``s_dec``,
    ``t_min`` (MJD days), and ``t_exptime`` (seconds).
    """
    cfg = config or FieldSequenceConfig()
    required = {"obs_id", "s_ra", "s_dec", "t_min", "t_exptime"}
    missing = required.difference(exposures.columns)
    if missing:
        raise ValueError(f"Missing required exposure columns: {sorted(missing)}")

    if exposures.empty:
        out = exposures.copy()
        out["ecliptic_lat_deg"] = pd.Series(dtype=float)
        out["sequence_id"] = pd.Series(dtype=str)
        return out

    df = exposures.copy()
    df["ecliptic_lat_deg"] = compute_ecliptic_latitude_deg(
        df["s_ra"].to_numpy(), df["s_dec"].to_numpy()
    )
    df = df[df["ecliptic_lat_deg"].abs() <= cfg.max_abs_ecliptic_lat_deg].copy()
    if df.empty:
        df["sequence_id"] = pd.Series(dtype=str)
        return df

    df = df.sort_values("t_min").reset_index(drop=True)
    coords = SkyCoord(
        ra=df["s_ra"].to_numpy() * u.deg,
        dec=df["s_dec"].to_numpy() * u.deg,
        frame="icrs",
    )

    assigned = np.full(len(df), -1, dtype=int)
    seq_counter = 0

    for idx in range(len(df)):
        if assigned[idx] != -1:
            continue
        anchor_coord = coords[idx]
        t_start = float(df.loc[idx, "t_min"])
        t_prev = t_start
        member_indices = [idx]

        for j in range(idx + 1, len(df)):
            if assigned[j] != -1:
                continue
            dt_start_hr = (float(df.loc[j, "t_min"]) - t_start) * 24.0
            if dt_start_hr > cfg.max_span_hours:
                break
            sep_arcmin = anchor_coord.separation(coords[j]).to_value(u.arcmin)
            if sep_arcmin > cfg.pointing_radius_arcmin:
                continue
            dt_gap_hr = (float(df.loc[j, "t_min"]) - t_prev) * 24.0
            if dt_gap_hr > cfg.max_gap_hours:
                continue
            member_indices.append(j)
            t_prev = float(df.loc[j, "t_min"])
            if len(member_indices) >= cfg.max_exposures:
                break

        if len(member_indices) >= cfg.min_exposures:
            for m in member_indices:
                assigned[m] = seq_counter
            seq_counter += 1

    kept = df[assigned >= 0].copy()
    kept["sequence_id"] = [f"seq_{sid:04d}" for sid in assigned[assigned >= 0]]
    return kept.reset_index(drop=True)

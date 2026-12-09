"""Offline regression tests for archive query builders and sequence selection."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from src.archive_query import (
    FieldSequenceConfig,
    build_mast_jwst_criteria,
    build_noirlab_decam_adql,
    compute_ecliptic_latitude_deg,
    select_shift_stack_sequences,
)


def test_ecliptic_latitude_uses_ecliptic_not_equatorial() -> None:
    # Summer solstice point (RA=90 deg, Dec=+23.44 deg) lies on the ecliptic (beta ~ 0 deg)
    lat = float(compute_ecliptic_latitude_deg(90.0, 23.44))
    assert abs(lat) < 0.1

    # Vernal equinox (RA=0, Dec=0) also lies on the ecliptic
    lat_eq = float(compute_ecliptic_latitude_deg(0.0, 0.0))
    assert abs(lat_eq) < 0.1


def test_build_noirlab_decam_adql_structure() -> None:
    sql = build_noirlab_decam_adql(
        ra_min_deg=150.0,
        ra_max_deg=151.0,
        dec_min_deg=10.0,
        dec_max_deg=11.0,
        min_exptime_s=90.0,
        bandpass="VR",
        mjd_min=60000.0,
        mjd_max=60100.0,
    )
    assert "FROM ivoa.obscore" in sql
    assert "instrument_name = 'DECam'" in sql
    assert "em_bandpass = 'VR'" in sql
    assert "calib_level >= 2" in sql
    assert "obs_release_date <= CURRENT_TIMESTAMP" in sql
    assert "t_min >= 60000.000000" in sql


def test_build_mast_jwst_criteria_known_programs() -> None:
    cosmos = build_mast_jwst_criteria("COSMOS-Web")
    assert cosmos["proposal_id"] == ["1727"]
    assert cosmos["instrument_name"] == "NIRCAM/IMAGE"
    assert cosmos["dataRights"] == "PUBLIC"

    uncover = build_mast_jwst_criteria("UNCOVER")
    assert uncover["proposal_id"] == ["2561"]


def test_select_shift_stack_sequences_groups_contiguous_ecliptic_frames() -> None:
    # 20 consecutive exposures on the ecliptic (RA=0, Dec=0), 5 min cadence
    t_ecl = 60500.0 + np.arange(20) * (5.0 / 1440.0)
    df_good = pd.DataFrame(
        {
            "obs_id": [f"decam_{i:02d}" for i in range(20)],
            "s_ra": np.full(20, 0.0),
            "s_dec": np.full(20, 0.0),
            "t_min": t_ecl,
            "t_exptime": np.full(20, 120.0),
        }
    )

    # 20 exposures far from the ecliptic (Dec=+60 deg at RA=0 -> |beta| > 50 deg)
    df_high_lat = pd.DataFrame(
        {
            "obs_id": [f"highlat_{i:02d}" for i in range(20)],
            "s_ra": np.full(20, 0.0),
            "s_dec": np.full(20, 60.0),
            "t_min": t_ecl,
            "t_exptime": np.full(20, 120.0),
        }
    )

    # 5 exposures on ecliptic (too short for min_exposures=15)
    df_short = pd.DataFrame(
        {
            "obs_id": [f"short_{i:02d}" for i in range(5)],
            "s_ra": np.full(5, 180.0),
            "s_dec": np.full(5, 0.0),
            "t_min": 60501.0 + np.arange(5) * (5.0 / 1440.0),
            "t_exptime": np.full(5, 120.0),
        }
    )

    combined = pd.concat([df_good, df_high_lat, df_short], ignore_index=True)
    selected = select_shift_stack_sequences(combined, FieldSequenceConfig(min_exposures=15))

    assert len(selected) == 20
    assert set(selected["sequence_id"]) == {"seq_0000"}
    assert all(selected["obs_id"].str.startswith("decam_"))


def test_select_shift_stack_sequences_missing_columns_raises() -> None:
    with pytest.raises(ValueError):
        select_shift_stack_sequences(pd.DataFrame({"obs_id": ["a"]}))

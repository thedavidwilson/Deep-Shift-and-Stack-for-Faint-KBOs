"""Offline regression tests for the recent community TNO exclusion registry."""

from __future__ import annotations

from src.known_exclusion import check_community_exclusions, is_program_excluded


def test_roman_program_1083_is_excluded() -> None:
    reason = is_program_excluded("ROMAN", "1083")
    assert reason is not None
    assert "1083" in reason
    assert is_program_excluded("DECAM", "2019A-0337") is None


def test_disc1_flagged_at_2018_discovery_epoch() -> None:
    hits = check_community_exclusions(
        ra_deg=202.737,
        dec_deg=-42.920,
        mjd=58223.344,
    )
    assert len(hits) == 1
    assert hits[0]["name"] == "rpinho_DISC1"
    assert float(hits[0]["separation_deg"]) < 0.01


def test_deep_2022_ecliptic_field_clear_of_rpinho_discoveries() -> None:
    # Our DEEP 2022-05-26 ecliptic pilot field (RA=214.95, Dec=-13.30, MJD=59726)
    hits = check_community_exclusions(
        ra_deg=214.95,
        dec_deg=-13.30,
        mjd=59726.05,
    )
    assert hits == []

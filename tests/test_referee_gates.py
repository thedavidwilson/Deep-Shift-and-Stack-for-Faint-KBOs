"""Offline unit tests for Gate A / B / C referee classification and orbit limits."""

from __future__ import annotations

from src.referee_gates import (
    classify_gate_a,
    classify_gate_b,
    classify_gate_c_nulls,
    compute_solar_elongation_and_bound_limits,
    wilson_interval,
)


def test_gate_a_three_state_classification() -> None:
    assert classify_gate_a(7.5, 4.1, 51) == "PASS"
    assert classify_gate_a(6.0, 2.5, 51) == "FAIL"
    assert classify_gate_a(8.0, 5.0, 12) == "UNDERPOWERED"


def test_gate_b_three_state_classification() -> None:
    assert classify_gate_b(0.05, 1.02, 240) == "PASS"
    assert classify_gate_b(0.05, 1.28, 240) == "FAIL"
    assert classify_gate_b(0.05, 1.02, 120) == "UNDERPOWERED"


def test_gate_c_nulls_and_wilson_interval() -> None:
    assert classify_gate_c_nulls(0, 20) == "PASS"
    assert classify_gate_c_nulls(0, 10) == "UNDERPOWERED"
    lo, hi = wilson_interval(80, 100)
    assert 0.70 < lo < 0.80 < hi < 0.88
    assert (hi - lo) <= 0.20


def test_solar_elongation_and_bound_limits_opposition_geometry() -> None:
    # Field near 214.87 deg RA, -12.45 deg Dec on 2022-05-27 (~29 deg past opposition)
    res = compute_solar_elongation_and_bound_limits(214.8686, -12.4452, 59726.0537, 3.213)
    assert 145.0 <= res["solar_elongation_deg"] <= 155.0
    assert res["d_bound_min_au"] < res["d_circ_au"] < res["d_bound_max_au"]
    assert 30.0 <= res["d_circ_au"] <= 45.0

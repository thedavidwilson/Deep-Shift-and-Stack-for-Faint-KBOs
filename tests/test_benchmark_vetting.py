"""Offline tests for the real-sky multimodal vetting benchmark manifest and metrics."""

from __future__ import annotations

from src.benchmark_vetting import BENCHMARK_ITEMS, compute_classification_metrics


def test_benchmark_items_exist_on_disk() -> None:
    assert len(BENCHMARK_ITEMS) == 9
    for item in BENCHMARK_ITEMS:
        assert item.stamp_path.exists(), f"Missing benchmark stamp: {item.stamp_path}"


def test_compute_classification_metrics() -> None:
    m = compute_classification_metrics(
        ["REAL", "REAL", "ARTIFACT", "ARTIFACT"],
        ["REAL", "ARTIFACT", "ARTIFACT", "REAL"],
    )
    assert m["tp"] == 1
    assert m["fp"] == 1
    assert m["fn"] == 1
    assert m["precision"] == 0.5
    assert m["recall"] == 0.5

"""Benchmark live gemini-embedding-2 + gemini-decision-1 vetting on real-sky DECam cutouts."""

from __future__ import annotations

from dataclasses import dataclass
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd

from src.model_router import ModelRouter
from src.vetting import vet_candidate


@dataclass(frozen=True)
class VettingBenchmarkItem:
    """Labeled real-sky DECam cutout for multimodal vetting evaluation."""

    candidate_id: str
    ground_truth: str  # "REAL" or "ARTIFACT"
    stamp_path: Path
    description: str


BENCHMARK_ITEMS: tuple[VettingBenchmarkItem, ...] = (
    VettingBenchmarkItem("KBO0001", "REAL", Path("figures/kbo_kbo0001_71frame_verification.png"), "71f verified KBO-like (z_cal=5.54)"),
    VettingBenchmarkItem("KBO0002", "REAL", Path("figures/kbo_kbo0002_71frame_verification.png"), "71f KBO-like candidate (z_cal=4.09)"),
    VettingBenchmarkItem("link21_sci_0000", "REAL", Path("figures/link21_sci0000_verification.png"), "40f 2021-05-16 KBO-like (S/N=14.04)"),
    VettingBenchmarkItem("MBA0001", "REAL", Path("figures/mba_cutouts/sci_0000.png"), "S29 MBA-like (z_cal=15.80)"),
    VettingBenchmarkItem("MBA0002", "REAL", Path("figures/mba_cutouts/sci_0003.png"), "S29 MBA-like (z_cal=15.84)"),
    VettingBenchmarkItem("MBA0003", "REAL", Path("figures/mba_cutouts/sci_0008.png"), "S29 MBA-like (z_cal=11.38)"),
    VettingBenchmarkItem("MBA0004", "REAL", Path("figures/mba_cutouts/sci_0011.png"), "S29 MBA-like (z_cal=9.12)"),
    VettingBenchmarkItem("sci_0005", "ARTIFACT", Path("figures/hdu1_sci_0005_verification.png"), "Rejected HDU 1 stationary residual (11.69s stat > 9.75s mov)"),
    VettingBenchmarkItem("null_0008", "ARTIFACT", Path("figures/kbo_cutouts_hdu3/null_0008.png"), "Rejected HDU 3 bright-star halo residual"),
)


def compute_classification_metrics(preds: list[str], truths: list[str]) -> dict[str, float]:
    """Compute precision, recall, and F1 for positive class ``REAL``."""
    tp = sum(1 for p, t in zip(preds, truths) if p == "REAL" and t == "REAL")
    fp = sum(1 for p, t in zip(preds, truths) if p == "REAL" and t == "ARTIFACT")
    fn = sum(1 for p, t in zip(preds, truths) if p != "REAL" and t == "REAL")
    prec = tp / (tp + fp) if (tp + fp) > 0 else 0.0
    rec = tp / (tp + fn) if (tp + fn) > 0 else 0.0
    f1 = (2 * prec * rec / (prec + rec)) if (prec + rec) > 0 else 0.0
    return {"tp": tp, "fp": fp, "fn": fn, "precision": round(prec, 3), "recall": round(rec, 3), "f1": round(f1, 3)}


def run_live_vetting_benchmark(
    out_csv: Path = Path("reports/vetting_benchmark.csv"),
    out_json: Path = Path("reports/vetting_benchmark_summary.json"),
) -> pd.DataFrame | None:
    """Run live gemini-embedding-2 + gemini-decision-1 across BENCHMARK_ITEMS."""
    if not (os.getenv("GEMINI_API_KEY") or os.getenv("GOOGLE_API_KEY")):
        print("GEMINI_API_KEY is not set. Set GEMINI_API_KEY in your environment and re-run `uv run python -m src.benchmark_vetting`.")
        return None

    real_protos = sorted(Path("figures/kbo_cutouts_hdu2/real_prototypes").glob("*.png"))
    if not real_protos:
        raise FileNotFoundError("Missing real prototype PNGs in figures/kbo_cutouts_hdu2/real_prototypes/")
    real_proto_bytes = real_protos[0].read_bytes()
    art_proto_bytes = Path("figures/kbo_cutouts_hdu3/null_0008.png").read_bytes()

    router = ModelRouter()
    rows = []
    for item in BENCHMARK_ITEMS:
        res = vet_candidate(
            router=router,
            candidate_id=item.candidate_id,
            stamp_png=item.stamp_path.read_bytes(),
            real_prototype_png=real_proto_bytes,
            artifact_prototype_png=art_proto_bytes,
            metadata_summary=item.description,
        )
        decision = res.decision_raw
        pred_label = "REAL" if str(decision).strip().upper().startswith("REAL") else "ARTIFACT"
        rows.append(
            {
                "candidate_id": item.candidate_id,
                "ground_truth": item.ground_truth,
                "predicted": pred_label,
                "embedding_real_sim": round(res.embedding_real_similarity, 4),
                "embedding_art_sim": round(res.embedding_artifact_similarity, 4),
                "decision_raw": str(decision),
            }
        )

    df = pd.DataFrame(rows)
    metrics = compute_classification_metrics(df["predicted"].tolist(), df["ground_truth"].tolist())
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out_csv, index=False)
    out_json.write_text(json.dumps(metrics, indent=2) + "\n", encoding="utf-8")
    print(df.to_string(index=False))
    print("Metrics:", metrics)
    return df


if __name__ == "__main__":
    run_live_vetting_benchmark()

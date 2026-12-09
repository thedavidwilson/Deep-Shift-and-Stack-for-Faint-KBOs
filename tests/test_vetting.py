"""Offline regression tests for multimodal candidate cutout vetting."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Mapping

import numpy as np

from src.vetting import (
    build_kbo_vetting_questions,
    cosine_similarity,
    render_candidate_stamp_png,
    vet_candidate,
)


@dataclass
class _FakeEmbedding:
    values: list[float]


@dataclass
class _FakeEmbedResponse:
    embeddings: list[_FakeEmbedding]


class _MockModelRouter:
    """Offline mock of ModelRouter for unit-testing embedding + decision calls."""

    def __init__(self) -> None:
        self.embed_calls: list[Any] = []
        self.decide_calls: list[tuple[Any, Mapping[str, Any]]] = []

    def embed(self, contents: Any) -> Any:
        self.embed_calls.append(contents)
        return _FakeEmbedResponse(embeddings=[_FakeEmbedding(values=[0.8, 0.6, 0.0])])

    def decide(self, shared_input: Any, questions: Mapping[str, Any]) -> Any:
        self.decide_calls.append((shared_input, questions))
        return {"is_real_moving_point_source": {"answer": "yes", "confidence": 0.94}}


def test_render_candidate_stamp_png_valid_png() -> None:
    stamp = np.zeros((21, 21), dtype=float)
    stamp[10, 10] = 5.0
    lc = np.ones(15, dtype=float)
    png_bytes = render_candidate_stamp_png(stamp, stamp, stamp, lc, title="Test KBO")
    assert png_bytes[:8] == b"\x89PNG\r\n\x1a\n"
    assert len(png_bytes) > 1000


def test_cosine_similarity_handles_zero_vector_with_nan() -> None:
    assert np.isnan(cosine_similarity(np.zeros(3), np.array([1.0, 0.0, 0.0])))
    assert np.isclose(cosine_similarity(np.array([1.0, 0.0]), np.array([1.0, 0.0])), 1.0)


def test_vet_candidate_routes_embedding_and_decision() -> None:
    mock_router = _MockModelRouter()
    stamp = np.zeros((21, 21), dtype=float)
    stamp[10, 10] = 3.0
    png_bytes = render_candidate_stamp_png(stamp, stamp, stamp, np.ones(10))

    real_proto = [np.array([0.8, 0.6, 0.0])]
    art_proto = [np.array([0.0, 0.0, 1.0])]

    res = vet_candidate(
        router=mock_router,  # type: ignore[arg-type]
        candidate_id="cand_0001",
        stamp_png_bytes=png_bytes,
        metadata_summary="S/N=8.7, clipped_S/N=7.9, rate=2.9 arcsec/hr",
        real_prototype_embeddings=real_proto,
        artifact_prototype_embeddings=art_proto,
    )

    assert res.candidate_id == "cand_0001"
    assert np.isclose(res.embedding_real_similarity, 1.0)
    assert np.isclose(res.embedding_artifact_similarity, 0.0)
    assert len(mock_router.embed_calls) == 1
    assert len(mock_router.decide_calls) == 1

    questions = build_kbo_vetting_questions()
    assert set(questions.keys()) == {
        "is_real_moving_point_source",
        "artifact_class",
        "morphology_quality",
    }

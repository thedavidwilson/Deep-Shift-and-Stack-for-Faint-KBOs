"""Multimodal candidate vetting with gemini-embedding-2 and gemini-decision-1."""

from __future__ import annotations

import asyncio
import io
from dataclasses import dataclass
from typing import Any, Mapping, Sequence

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from src.model_router import ModelRouter


@dataclass(frozen=True)
class VettingResult:
    """Structured AI vetting output for one shift-and-stack candidate."""

    candidate_id: str
    embedding_real_similarity: float
    embedding_artifact_similarity: float
    decision_raw: Any


def render_candidate_stamp_png(
    mean_stamp: np.ndarray,
    median_stamp: np.ndarray,
    clipped_stamp: np.ndarray,
    light_curve: np.ndarray,
    title: str = "KBO Shift-and-Stack Candidate",
) -> bytes:
    """Render a 4-panel diagnostic PNG (mean, median, clipped coadds + epoch flux)."""
    fig, axes = plt.subplots(1, 4, figsize=(10, 2.6), dpi=120)
    panels = [
        ("Mean Stack", mean_stamp),
        ("Median Stack", median_stamp),
        ("Clipped Stack", clipped_stamp),
    ]
    for ax, (label, img) in zip(axes[:3], panels):
        finite = img[np.isfinite(img)]
        if finite.size > 0:
            vmin, vmax = np.percentile(finite, [5, 99.5])
        else:
            vmin, vmax = 0.0, 1.0
        ax.imshow(img, origin="lower", cmap="gray", vmin=vmin, vmax=vmax)
        cy, cx = img.shape[0] // 2, img.shape[1] // 2
        ax.axvline(cx, color="cyan", lw=0.5, alpha=0.4)
        ax.axhline(cy, color="cyan", lw=0.5, alpha=0.4)
        ax.set_title(label, fontsize=8)
        ax.set_xticks([])
        ax.set_yticks([])

    axes[3].plot(np.arange(len(light_curve)), light_curve, "o-", ms=3, lw=1.0, color="#1f77b4")
    axes[3].axhline(0.0, color="gray", ls="--", lw=0.7)
    axes[3].set_title("Epoch Flux", fontsize=8)
    axes[3].set_xlabel("Frame", fontsize=7)
    axes[3].tick_params(labelsize=7)

    fig.suptitle(title, fontsize=9)
    fig.tight_layout()

    buf = io.BytesIO()
    fig.savefig(buf, format="png")
    plt.close(fig)
    return buf.getvalue()


def cosine_similarity(vec_a: np.ndarray, vec_b: np.ndarray) -> float:
    """Compute cosine similarity between two 1D vectors; returns NaN if degenerate."""
    a = np.asarray(vec_a, dtype=float)
    b = np.asarray(vec_b, dtype=float)
    denom = float(np.linalg.norm(a) * np.linalg.norm(b))
    if denom <= 0.0 or not np.isfinite(denom):
        return float("nan")
    return float(np.dot(a, b) / denom)


def _extract_embedding_vector(embed_response: Any) -> np.ndarray:
    """Extract a 1D float vector from a google-genai embed_content response."""
    if hasattr(embed_response, "embeddings") and embed_response.embeddings:
        return np.asarray(embed_response.embeddings[0].values, dtype=float)
    if hasattr(embed_response, "embedding") and embed_response.embedding is not None:
        return np.asarray(embed_response.embedding.values, dtype=float)
    if isinstance(embed_response, Mapping) and "values" in embed_response:
        return np.asarray(embed_response["values"], dtype=float)
    raise ValueError("Unsupported embedding response structure.")


def embed_cutout_stamp(
    router: ModelRouter,
    stamp_png_bytes: bytes,
    caption: str = "Shifted coadd cutout of a candidate moving Kuiper Belt Object.",
) -> np.ndarray:
    """Embed a candidate cutout stamp using ``gemini-embedding-2`` via ModelRouter."""
    from google.genai import types

    contents = [
        caption,
        types.Part.from_bytes(data=stamp_png_bytes, mime_type="image/png"),
    ]
    response = router.embed(contents=contents)
    return _extract_embedding_vector(response)


def build_kbo_vetting_questions() -> dict[str, dict[str, Any]]:
    """Build calibrated ``gemini-decision-1`` questions for KBO real/bogus vetting."""
    return {
        "is_real_moving_point_source": {
            "type": "noul",
            "instructions": (
                "Does the central source in the mean, median, and sigma-clipped "
                "coadd cutouts appear as a compact, round PSF-like point source "
                "with consistent positive flux across epochs?"
            ),
        },
        "artifact_class": {
            "type": "choice",
            "instructions": (
                "Which morphological class best describes the central feature in "
                "the stacked cutout?"
            ),
            "criteria": {
                "real_point_source": "Compact circular PSF-like point source centered on the crosshair in mean, median, and clipped stacks.",
                "cosmic_ray_residual": "Sharp single-frame spike that disappears in median/clipped stacks.",
                "satellite_or_meteor_streak": "Elongated linear trail or bright streak across the stamp.",
                "bad_column_or_detector_artifact": "Vertical/horizontal column streak, stationary residual, or bright-star halo.",
                "background_noise_fluctuation": "Diffuse random noise peak with no consistent point source.",
            },
        },
        "morphology_quality": {
            "type": "score",
            "instructions": (
                "Rate how cleanly the stacked cutout matches a real moving point "
                "source (0 = obvious artifact/noise, 10 = textbook isolated PSF)."
            ),
            "criteria": [
                "Compact circular PSF-like core centered on the crosshair in mean, median, and clipped stacks.",
                "Consistent positive epoch flux without vertical detector streaks or bright-star halo residuals.",
            ],
        },
    }


def vet_candidate(
    router: ModelRouter,
    candidate_id: str,
    stamp_png_bytes: bytes,
    metadata_summary: str,
    real_prototype_embeddings: Sequence[np.ndarray] | None = None,
    artifact_prototype_embeddings: Sequence[np.ndarray] | None = None,
) -> VettingResult:
    """Run two-stage multimodal vetting: ``gemini-embedding-2`` + ``gemini-decision-1``."""
    from google.genai import types

    vec = embed_cutout_stamp(router, stamp_png_bytes, caption=metadata_summary)

    real_sim = (
        float(np.nanmax([cosine_similarity(vec, p) for p in real_prototype_embeddings]))
        if real_prototype_embeddings
        else float("nan")
    )
    artifact_sim = (
        float(np.nanmax([cosine_similarity(vec, p) for p in artifact_prototype_embeddings]))
        if artifact_prototype_embeddings
        else float("nan")
    )

    shared_input = [
        {"type": "text", "text": metadata_summary},
        {"type": "image", "data": stamp_png_bytes, "mime_type": "image/png"},
    ]
    decision_resp = router.decide(
        shared_input=shared_input,
        questions=build_kbo_vetting_questions(),
    )

    return VettingResult(
        candidate_id=candidate_id,
        embedding_real_similarity=real_sim,
        embedding_artifact_similarity=artifact_sim,
        decision_raw=decision_resp,
    )


def vet_candidates_concurrent(
    router: ModelRouter,
    candidates: Sequence[Mapping[str, Any]],
    *,
    real_prototype_embeddings: Sequence[np.ndarray] | None = None,
    artifact_prototype_embeddings: Sequence[np.ndarray] | None = None,
    max_concurrency: int = 6,
) -> list[VettingResult]:
    """Vet a batch of candidates concurrently with bounded parallelism."""

    async def _run() -> list[VettingResult]:
        sem = asyncio.Semaphore(max(1, max_concurrency))

        async def _one(item: Mapping[str, Any]) -> VettingResult:
            async with sem:
                return await asyncio.to_thread(
                    vet_candidate,
                    router,
                    str(item["candidate_id"]),
                    item["stamp_png_bytes"],
                    str(item["metadata_summary"]),
                    real_prototype_embeddings=real_prototype_embeddings,
                    artifact_prototype_embeddings=artifact_prototype_embeddings,
                )

        return list(await asyncio.gather(*(_one(c) for c in candidates)))

    return asyncio.run(_run())

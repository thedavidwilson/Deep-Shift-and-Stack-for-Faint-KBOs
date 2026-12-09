# Scientific Peer-Review Report (Six-Stage Scaffold Audit)

**Repository:** `Deep-Shift-and-Stack-for-Faint-KBOs`  
**Audit Date:** 2026-12-09  
**Automated Audit Output:** [peer_review_audit.json](peer_review_audit.json)  
**Executive Verdict:** **PASS (Scaffold Ready for Archival Data Ingestion)** — 0 `CRITICAL`, 0 `MAJOR`, 2 `MINOR` items noted for real-sky execution.

---

## 1. Automated Audit & Regression Summary

* **Automated `astro-peer-reviewer` scan:**
  * Prose files scanned: `5` (`README.md`, `docs/results.md`, `docs/process.md`, `docs/science.md`, `docs/acronyms.md`)
  * Static code red flags: `0`
  * Pinned astronomy libraries: `astropy`, `astroquery`, `jax`
  * Reinvented-wheel flags: `0`
* **`scientific-prose-audit` (`scan_prose.py`):**
  * Flagged LLM words: `0` across all 5 Markdown documents
  * Flagged formulaic phrases: `0` across all 5 Markdown documents
  * Hardware-framing check ("laptop"): `0` occurrences in `README.md` and `docs/*.md`
* **Offline Regression Suite (`uv run pytest -v`):**
  * `14/14` tests passed (coordinate frame transformation, ADQL/MAST query construction, opposition rate physics, $\sqrt{N}$ injection-recovery, leave-one-out cosmic-ray rejection, `NaN` masking, null-velocity control, and mocked `ModelRouter` multimodal vetting).
* **Offline Injection-Recovery Benchmark (`uv run python -m src.pipeline --demo`):**
  * Injected moving PSF source at $(x_0=38, y_0=32, v_x=-5.0, v_y=0.0)$ with single-frame $\text{S/N} = 2.0$ across 20 frames.
  * Recovered peak at $(x_0=38.0, y_0=32.0, v_x=-5.0, v_y=0.0)$ with $\text{S/N} = 8.98$ (theoretical $2.0\sqrt{20} = 8.94$) and leave-one-out $\text{S/N}_{\text{clip}} = 8.34$.
  * Prograde null-velocity control cone: `0` detections above $\text{S/N} = 7.0$.

---

## 2. Six-Pillar Referee Assessment

| Pillar | Status | Verified Evidence |
| :--- | :--- | :--- |
| **Physical Correctness** | PASS | `src/archive_query.py` converts ICRS `(RA, Dec)` to `GeocentricTrueEcliptic` latitude (tested at summer solstice `RA=90, Dec=+23.44 -> beta ~ 0`); `src/shift_stack.py` derives opposition angular rate from `astropy.constants.GM_sun` and `au`. |
| **Statistical Integrity** | PASS | Matched-filter maps compute $\Psi_i = (I_i W_i) \star P_i$ and $\Phi_i = W_i \star P_i^2$; masked or invalid variance pixels receive $W_i = 0$; pixels with $\Phi_{\text{stack}} \le 0$ or insufficient valid frames return `NaN` (never silent `0.0`). |
| **Distance & Selection Bias** | PASS | Prograde $180^\circ$-rotated null-velocity control cone built into `build_velocity_grid(..., null_control=True)` and `src/pipeline.py`; short-arc orbit degeneracy and MBA trailing loss documented in `docs/results.md` and `docs/science.md`. |
| **Honest Calibration** | PASS | No fabricated real-sky counts; all archive tables explicitly marked `TBD`; synthetic benchmark clearly separated from sky results; degenerate cosine similarity returns `NaN`. |
| **Catalog–Manuscript Sync** | PASS | `README.md`, `docs/results.md`, `docs/process.md`, `docs/science.md`, and `docs/acronyms.md` are mutually consistent and cross-linked. |
| **Authentic Prose** | PASS | `scan_prose.py` reports 0 flagged words and 0 flagged phrases across all documentation files. |

---

## 3. Prioritized Findings

### `MINOR-01`: Multi-peak spatial/velocity clustering (NMS) not yet implemented for dense sky fields
* **Severity:** `MINOR`
* **Category:** `Data Processing & Code`
* **Affected Files:** `src/shift_stack.py` (`search_velocity_grid`, lines 215–265)
* **Verified Evidence:** In the synthetic demo (`src/pipeline.py --demo`), one injected KBO produced 9 adjacent threshold-crossing grid peaks across neighboring $(v_x, v_y)$ cells.
* **Scientific Impact:** Adjacent velocity-grid cells trigger duplicate candidate rows for the same physical object unless clustered by $(x_0, y_0, v_x, v_y)$ before AI vetting and candidate counting.
* **Remediation Steps:** Add a 4D non-maximum suppression / DBSCAN clustering step on `(x0_pix, y0_pix, vx_pix_per_hr, vy_pix_per_hr)` before counting unique candidates on real sky frames.
* **Verification Check:** Confirm a single injected synthetic KBO collapses to exactly 1 clustered candidate row.

### `MINOR-02`: JWST L2-centric barycentric/parallax correction required when converting sky rates to heliocentric distance
* **Severity:** `MINOR`
* **Category:** `Science & Astrophysics`
* **Affected Files:** `src/shift_stack.py` (`opposition_angular_rate_arcsec_per_hr`, lines 39–53)
* **Verified Evidence:** `opposition_angular_rate_arcsec_per_hr` uses the circular-orbit opposition approximation centered on Earth ($1\,\text{AU}$).
* **Scientific Impact:** For JWST NIRCam deep fields observed near quadrature (typical solar elongation $85^\circ\text{–}135^\circ$) from L2 ($1.01\,\text{AU}$), the opposition approximation overestimates the apparent angular rate and must be replaced by exact elongation-dependent reflex motion and JPL Horizons L2 ephemerides during real-sky JWST runs.
* **Remediation Steps:** Add a solar-elongation factor $\cos\alpha$ (and L2 observer vector via `astroquery.jplhorizons` `@jwst`) before interpreting JWST sky rates as heliocentric distances.
* **Verification Check:** Cross-check predicted JWST apparent rate of a known KBO against JPL Horizons `@jwst` ephemeris within $0.05''\,\text{hr}^{-1}$.

# Scientific Peer-Review Report (Six-Stage Audit)

**Repository:** `Deep-Shift-and-Stack-for-Faint-KBOs`  
**Audit Date:** 2026-12-10  
**Automated Audit Output:** [peer_review_audit.json](peer_review_audit.json)  
**Executive Verdict:** **PASS (Real-Sky DECam Campaign Verified & MPC-Submitted)** — `0` `CRITICAL`, `0` `MAJOR`, `3` deferred `MINOR` items (`MINOR-01` from the initial scaffold audit is now `RESOLVED`).

---

## 1. Automated Audit & Regression Summary

* **Deterministic Verification Script (`.\verify.ps1`):** `ALL CHECKS PASSED`
* **Unit & Regression Suite (`uv run pytest -v`):**
  * `27/27` tests passed (`9.86 s`), covering ecliptic coordinate transforms, NOIRLab/MAST query builders, ADES PSV export (`KBO0001` & `KBO0002`, `mode=CCD`, `photCat=Gaia2`, `notes=K`, comment line-length limits), community TNO exclusion registry (`rpinho/planet-hunt` `DISC1` & `2026 GM21`, Roman Program `1083`), split-half template subtraction, opposition angular rate physics, `180°` null-velocity rotation, `4D` candidate clustering (`cluster_candidates_4d`), `NaN` masking, leave-one-out cosmic-ray rejection, and mocked `ModelRouter` multimodal vetting.
* **Acronym Coverage & Guardrails (`scripts/check_acronyms.py`):**
  * `55` acronyms defined alphabetically in `docs/acronyms.md`; `Acronym coverage: OK`; `0` prohibited hardware-framing terms.
* **Automated `astro-peer-reviewer` & `scientific-prose-audit` (`scan_prose.py`):**
  * Prose files scanned: `5` (`README.md`, `docs/results.md`, `docs/process.md`, `docs/science.md`, `docs/acronyms.md`)
  * Flagged LLM words / formulaic phrases / duplicate sentences: `0` across all `5` files
  * Static code red flags: `0`; reinvented-wheel flags: `0`
  * Pinned astronomy libraries: `astropy`, `astroquery`, `jax`

---

## 2. Six-Pillar Referee Assessment

| Pillar | Status | Verified Evidence |
| :--- | :--- | :--- |
| **Physical Correctness** | PASS | `src/archive_query.py` uses `GeocentricTrueEcliptic`; `src/shift_stack.py` uses `astropy.constants.GM_sun` and `au` plus WCS-aware `build_ecliptic_wcs_velocity_grid` (`CD1_2 = +0.262''/px`, `CD2_1 = -0.262''/px` on DECam `S29`/`S30`); all ADES PSV timestamps use exposure-midpoint UTC (`MJD_mid = MJD_start + exptime / 172800`). |
| **Statistical Integrity** | PASS | Matched-filter maps compute $\Psi_i = (I_i W_i) \star P_i$ and $\Phi_i = W_i \star P_i^2$; masked pixels propagate as `NaN`; split-half end-cap subtraction prevents slow-KBO self-subtraction; every real-sky discovery is verified over `71` frames (`2.89 hr`) using an independent `2022-05-26` external template and tested against stationary `(0,0)` on the exact same pixel. |
| **Distance & Selection Bias** | PASS | `180°`-rotated prograde null-velocity controls run across all searches (`0` false positives in the MBA cone; `1` null survivor `HDU 3 / null_0008` in the 6-CCD KBO sweep rejected visually as a bright-star halo residual); secondary `HDU 1 / sci_0005` honestly rejected (`11.69σ` stationary vs. `9.75σ` moving); short-arc degeneracy and trailing loss documented in `docs/results.md` and `docs/science.md`. |
| **Honest Calibration** | PASS | `MAGZERO = 31.42` from DECam Community Pipeline headers; empirical `7`-epoch RMS (`0.199''` for `KBO0001`, `0.398''` for `KBO0002`) and `5`-epoch RMS (`0.000''–0.407''` for `MBA0001`–`MBA0006`) computed directly from independent sub-stacks; JPL `sb_ident.api` (`W84`, `V <= 28`) cleared all `8` submitted objects against known small bodies (`2015 GT50`, `2022 EY10`, `2007 TM430`, `2016 UF219`, `2014 WC171`, `44910 (1999 VX24)` recovered in the same queries, confirming lookup depth). |
| **Catalog–Manuscript Sync** | PASS | `README.md` and `docs/results.md` match `data/KBO0001_W84.psv` (`Submission ID 2026-12-10T03:55:07.779_0000COSp`, `valid`), `data/KBO0002_W84.psv` (`Submission ID 2026-12-10T13:44:05.749_0000COX9`, `valid`), `data/MBA_S29_W84.psv` (`Submission ID 2026-12-10T14:38:01.663_0000COXM`, `valid`), `data/mba_cleared_catalog.csv`, `data/mba_jpl_clearance.json`, and Skydex (`skydex.org/decam-deep-kbo0001`, `macrogrants/skydex#110`). |
| **Authentic Prose** | PASS | `scan_prose.py` reports `0` flagged words, `0` flagged phrases, and `0` duplicate sentences across all `5` Markdown documents. |

---

## 3. Prioritized Findings & Resolution Status

### `MINOR-01` *(RESOLVED)*: 4D spatial/velocity clustering (NMS) for dense sky fields
* **Status:** **RESOLVED** in `src/shift_stack.py` (`cluster_candidates_4d`) and verified by `tests/test_shift_stack.py::test_cluster_candidates_4d_collapses_adjacent_peaks` as well as real-sky clustering (`30` MBA peaks collapsed to `6` unique objects).

### `MINOR-02` *(Deferred — JWST Phase)*: JWST L2-centric barycentric/parallax correction
* **Severity:** `MINOR`
* **Category:** `Science & Astrophysics`
* **Affected Files:** `src/shift_stack.py` (`opposition_angular_rate_arcsec_per_hr`)
* **Verified Evidence:** `opposition_angular_rate_arcsec_per_hr` uses the circular-orbit opposition approximation centered on Earth (`1 AU`), which is appropriate for all current ground-based DECam (`W84`) detections near opposition (`29°` elongation, $\cos 29^\circ = 0.875$).
* **Scientific Impact:** Before running real-sky JWST NIRCam deep fields (`COSMOS-Web`, `JADES`, `UNCOVER`) near quadrature from L2 (`1.01 AU`), sky rates must be converted using exact solar elongation and JPL Horizons `@jwst` observer vectors.
* **Remediation Steps:** Add a solar-elongation factor and `@jwst` L2 ephemeris check in `src/shift_stack.py` when executing the JWST phase.
* **Verification Check:** Cross-check predicted JWST apparent rate of a known KBO against JPL Horizons `@jwst` ephemeris within `0.05'' hr^-1`.

### `MINOR-03` *(Deferred — API Key)*: Live `gemini-embedding-2` + `gemini-decision-1` execution on real-sky cutouts
* **Severity:** `MINOR`
* **Category:** `Data Processing & Code`
* **Affected Files:** `src/model_router.py`, `src/vetting.py`
* **Verified Evidence:** `GEMINI_API_KEY` is not configured in the local execution environment; `tests/test_vetting.py` validates `vet_candidate` offline with a mocked `ModelRouter`, while real-sky candidates (`KBO0001`, `KBO0002`, `sci_0005`, `null_0008`, `MBA0001`–`MBA0006`) were vetted via independent-template `71`-frame verification, stationary `(0,0)` tests, and direct cutout inspection.
* **Remediation Steps:** Set `GEMINI_API_KEY` and run `src/pipeline.py --vet` on the real-sky candidate stamps to benchmark live `gemini-embedding-2` + `gemini-decision-1` precision/recall against the manual/statistical labels.
* **Verification Check:** Confirm live `vet_candidate` scores separate the `8` verified moving objects from `sci_0005` and `null_0008`.

### `MINOR-04` *(Open Follow-Up)*: Single-night `2.89 hr` arc orbital degeneracy
* **Severity:** `MINOR`
* **Category:** `Conclusions & Claims`
* **Affected Files:** `docs/results.md`, `docs/science.md`
* **Verified Evidence:** All `8` MPC-submitted objects (`KBO0001`, `KBO0002`, `MBA0001`–`MBA0006`) are measured over a single `2.89 hr` (`2022-05-26/27`) arc; repeat visits on `2022-05-26` (3 dark frames) and `2022-05-27` (4 frames) were too shallow (`~3σ` expected) for independent `>5σ` second-night KBO recovery.
* **Remediation Steps:** Search deeper archival DEEP (`2021`/`2023`) or future Rubin LSST epochs along the `2.89 hr` sky-plane extrapolation cone to link a second night/opposition and fit a full barycentric orbit.
* **Verification Check:** Orbit-fit residual `< 0.5''` across multi-night arcs in `find_orb` or MPC `MPChecker`.

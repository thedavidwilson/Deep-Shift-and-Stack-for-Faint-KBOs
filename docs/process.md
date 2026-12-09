# Process & Pipeline

[← Back to Project Overview](../README.md) · [Results](results.md) · [The Science](science.md) · [Acronyms](acronyms.md)

---

## 1. Data Sources & Queries

Archive discovery and exposure grouping are implemented in [src/archive_query.py](../src/archive_query.py):

* **NOIRLab Astro Data Archive (DECam):** Queries `ivoa.obscore` via ADQL (`build_noirlab_decam_adql`) for calibrated (`calib_level >= 2`) public `r`- or `VR`-band exposures with exposure time $\ge 60\,\text{s}$. Pointings are converted from ICRS $(\alpha, \delta)$ to Geocentric True Ecliptic latitude $\beta$ via `astropy.coordinates` and filtered to $|\beta| \le 15^\circ$.
* **MAST (JWST NIRCam):** Builds `astroquery.mast` query criteria (`build_mast_jwst_criteria`) targeting public calibrated (`calib_level = 2`) NIRCam exposures in wide filters (`F115W`, `F150W`, `F200W`, `F277W`) from deep-field programs including COSMOS-Web (PID 1727), JADES (PID 1180/1210/3215), and UNCOVER (PID 2561).
* **Sequence Grouping:** `select_shift_stack_sequences` groups exposures sharing a pointing within $3'$ into contiguous 15–40 frame blocks (maximum inter-frame gap 1 hr, total span $\le 6$ hr), targeting 1–3 fields (~1–3 GB total download volume).

## 2. Pre-Processing & Matched-Filter Shift-and-Stack

The shift-and-stack search engine is implemented in [src/shift_stack.py](../src/shift_stack.py) and follows the matched-filter formulation of KBMOD (Whidden et al. 2019, AJ, 157, 119):

1. **Image Preparation:** Subtract static sky and stationary sources (via template difference imaging or median-stack subtraction), retain per-pixel variance maps $V_i(x, y)$, and set inverse variance $W_i = 0$ for masked, saturated, or non-finite pixels.
2. **Matched-Filter Maps:** For each exposure $i$, compute $\Psi_i = (I_i W_i) \star P_i$ and $\Phi_i = W_i \star P_i^2$ using the exposure PSF kernel $P_i$.
3. **Velocity Grid Search:** Shift $\Psi_i$ and $\Phi_i$ along trial velocity vectors $(v_x, v_y)$ using either the JAX-accelerated kernel (`jax.vmap` bilinear shifting), the identical NumPy/SciPy CPU fallback, or an external KBMOD run when GPU hardware is available.
4. **Leave-One-Out Cosmic-Ray Guard:** Compute both full-stack $\nu = \Psi_{\text{stack}} / \sqrt{\Phi_{\text{stack}}}$ and leave-one-out $\nu_{\text{clip}}$ (dropping the single highest-$\Psi$ epoch per pixel). Pixels with $\Phi_{\text{stack}} \le 0$ or fewer than $N_{\min}$ valid frames are recorded as `NaN` rather than zero.
5. **Null-Velocity Control:** Repeat the exact same search on a $180^\circ$-rotated (prograde) velocity cone where real opposition KBOs cannot reside, giving an empirical false-positive benchmark on the same detector noise and background residuals.
6. **Known-Body & Community Discovery Clearance (`src/known_exclusion.py`):** Before claiming any new outer Solar System candidate, cross-match against MPC / JPL SBDB / SkyBoT *and* our local exclusion registry of newly submitted community discoveries (including `rpinho/planet-hunt` DECam `DISC1` and `2026 GM21`, `rpinho` NASA Roman Space Telescope Program `1083` [128 moving objects / 30 TNOs], and `huangzs/decam-tno-candidates`). Any MPC submission uses exposure-midpoint timestamps ($\text{MJD}_{\text{mid}} = \text{MJD-OBS} + t_{\text{exp}} / 172800$) and a different-night blank-sky pixel check at the candidate coordinates.

## 3. Automated AI Model Routing (`src/model_router.py` & `src/vetting.py`)

Surviving $\text{S/N} > 7$ peaks are rendered into 4-panel PNG cutouts (mean stack, median stack, $3\sigma$-clipped stack, and central $3\times 3$ aperture epoch light curve) and vetted through [src/model_router.py](../src/model_router.py) and [src/vetting.py](../src/vetting.py):

| Pipeline Task | Router Tier | Model Used | Purpose |
| :--- | :--- | :--- | :--- |
| Bulk metadata filtering | `batch_triage` | `gemini-3.5-flash-lite` | Fast screening of exposure headers and archive logs |
| Cutout embedding & clustering | `embed_multimodal` | `gemini-embedding-2` | Embedding stacked cutouts to measure similarity to known artifact archetypes vs. synthetic PSF templates |
| Calibrated real/bogus scoring | `vet_decision` | `gemini-decision-1` | Structured yes/no, artifact-class choice, and 0–10 morphology rubric scores separating true moving point sources from cosmic-ray residuals, satellite streaks, and bad-column artifacts |
| Candidate dossier synthesis | `research_synth` | `gemini-4-neon` | Summarizing ephemeris cross-matches (SkyBoT/MPC) and field notes |
| Math & systematics review | `deep_audit` | `gemini-4-carbon` | Auditing detection efficiency, priors, and documentation |

## 4. Final Scientific Peer Review

Before releasing candidate catalogs or a manuscript, the repository undergoes a six-stage *A&A*/*ApJ*-grade peer review modeled on `astro-peer-reviewer` (deterministic code and catalog checks, statistical assumption audit, `scientific-prose-audit`, and a `CRITICAL`/`MAJOR`/`MINOR` remediation report in `reports/peer_review_report.md`).

## 5. Reproducibility

```bash
uv sync
uv run python -m src.pipeline --demo
uv run pytest -v
```

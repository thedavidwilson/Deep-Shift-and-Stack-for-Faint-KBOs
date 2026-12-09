# Results & Candidate Catalog

[← Back to Project Overview](../README.md) · [Process & Pipeline](process.md) · [The Science](science.md) · [Acronyms](acronyms.md)

---

## 1. Summary of Candidate Selection

*Update this funnel after running the pipeline on downloaded DECam or JWST NIRCam FITS sequences. Do not enter placeholder numbers as observed sky counts.*

| Stage | Filter / Check | Science Cone | Null-Control Cone |
| :--- | :--- | :--- | :--- |
| 1. Sequence Selection | 15–40 consecutive public exposures within $\|\beta\| \le 15^\circ$ | *TBD* | *TBD* |
| 2. Matched-Filter Stack | Peak $\text{S/N} \ge 7.0$ and leave-one-out $\text{S/N}_{\text{clip}} \ge 5.5$ | *TBD* | *TBD* |
| 3. Embedding Triage | `gemini-embedding-2` nearest-neighbor artifact rejection | *TBD* | *TBD* |
| 4. Decision Vetting | `gemini-decision-1` calibrated real-source score | *TBD* | *TBD* |
| 5. Known-Body Cross-Match | SkyBoT / MPC ephemeris match to separate known vs. new objects | *TBD* | *TBD* |

---

## 2. Offline Synthetic Injection-Recovery Benchmark

Before running on archival sky frames, `src/pipeline.py --demo` verifies the matched-filter shift-and-stack kernel on a 20-frame Gaussian-noise cube with a synthetic moving PSF source injected at single-frame $\text{S/N} \approx 2.0$ (expected stacked $\text{S/N} \approx 2.0\sqrt{20} \approx 8.9$).

* **Expected behavior:** The science velocity cone recovers the injected source at $\text{S/N} > 7$ within 1 pixel of the true initial position and velocity, while the prograde null-velocity control cone yields zero detections above threshold.
* **Reproduce locally:** Run `uv run python -m src.pipeline --demo` or `uv run pytest -v`.

---

## 3. Vetted Candidates

*Insert verified candidate table (`candidate_id`, field/instrument, epoch MJD, RA/Dec, angular rate $\dot{\theta}$, position angle, stacked $\text{S/N}$, $\text{S/N}_{\text{clip}}$, estimated $r$ or NIRCam magnitude, `gemini-decision-1` score, and MPC/SkyBoT match status) once archival runs complete, and embed diagnostic stamps from `../figures/`.*

---

## 4. Caveats & Open Follow-Up

* **Short-arc orbit degeneracy:** A single 2–6 hour sequence constrains the sky-plane angular rate $(\dot{\alpha}\cos\delta, \dot{\delta})$ and gives an approximate heliocentric distance $d$, but cannot uniquely determine orbital eccentricity or inclination without multi-night recovery.
* **Trailing loss for MBAs:** Fast-moving Main Belt Asteroids ($\sim 25\text{–}40''\,\text{hr}^{-1}$) can trail across multiple pixels within a single 120–300 s exposure, reducing point-source matched-filter efficiency compared with slower KBOs ($1\text{–}5''\,\text{hr}^{-1}$).
* **JWST parallax geometry:** JWST orbits the Sun–Earth L2 point rather than Earth's surface, so ephemeris cross-matching and opposition-rate conversions for NIRCam visits must use L2-centric geometry via JPL Horizons.

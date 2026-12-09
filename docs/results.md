# Results & Candidate Catalog

[← Back to Project Overview](../README.md) · [Process & Pipeline](process.md) · [The Science](science.md) · [Acronyms](acronyms.md)

---

## 1. Pilot Run Summary (DEEP `2019A-0337`, 2021-05-07, CCD `S29`)

First end-to-end real-sky pilot on 20 downloaded 120 s DECam `VR`-band exposures (`RA = 218.95°`, `Dec = -12.81°`, $\beta = +2.32^\circ$, `191 MB` total for `ooi`/`oow`/`ood` HDU 1). One exposure (`c4d_210507_005229`) was dropped automatically for a 1465 px pointing jump, leaving `19` aligned frames (`3000 × 1500` px central crop, `0.79 hr` baseline, median `FWHM = 7.11 px`).

| Stage | Filter / Check | Science Cone | Null-Control Cone |
| :--- | :--- | :--- | :--- |
| 1. Sequence Selection | 20 consecutive exposures within $\|\beta\| \le 5^\circ$ (19 overlapping after WCS check) | 19 frames | 19 frames |
| 2. Baseline Stack (15σ mask) | Peak $\text{S/N} \ge 7.0$, $\text{S/N}_{\text{clip}} \ge 5.5$ (dominated by cloudy-night star dipoles) | 137 | 135 |
| 3. Cleaned Stack (5σ + temporal mask + epoch consistency) | `pos_epoch_frac >= 0.65`, `median_epoch_snr >= 0.90` (`98.1%` CCD unmasked) | 0 | 0 |
| 4. Multimodal AI Vetting | `gemini-embedding-2` + `gemini-decision-1` (pending `GEMINI_API_KEY` on clear-night targets) | *Pending* | *Pending* |
| 5. Known-Body Cross-Match | SkyBoT / MPC ephemeris match | *Pending* | *Pending* |

*Note on 2021-05-07 observing conditions:* Header `MAGZERO` values dropped from `28.8` (frames 1–7) to `25.2` and `NaN` (frames 11–19) due to mid-sequence clouds, reducing single-CCD depth by $\sim 3.5$ mag relative to a clear photometric night. Selecting a photometric sequence (`MAGZERO >= 30.0`, `FWHM <= 4.5 px`) is the next data-selection priority.

---

## 2. Real-Sky Synthetic Injection-Recovery Benchmark

To verify that the cleaned static-star mask and epoch-consistency cuts preserve faint moving point sources on real DECam noise, 4 synthetic PSF KBOs were injected directly into the aligned 19-frame `S29` cube at the center of the retrograde velocity cone:

| Target Single-Frame S/N | Expected Stacked S/N ($\times\sqrt{19}$) | Recovered | Recovered S/N | Clipped S/N ($\text{S/N}_{\text{clip}}$) |
| :--- | :--- | :--- | :--- | :--- |
| `1.5` | `6.54` (below 7.0 cut) | No | `NaN` | `NaN` |
| `2.0` | `8.72` | **Yes** | `9.21` | `8.74` |
| `2.5` | `10.90` | **Yes** | `11.15` | `10.44` |
| `3.0` | `13.08` | **Yes** | `13.07` | `12.33` |

* **Reproduce locally:** Run `uv run python -m src.pipeline --demo` (synthetic Gaussian cube), `uv run python -m src.pipeline --manifest data/pilot_manifest.csv` (real DECam pilot), or `uv run pytest -v` (`17/17` passing).

---

## 3. Vetted Candidates

*Insert verified candidate table (`candidate_id`, field/instrument, epoch MJD, RA/Dec, angular rate $\dot{\theta}$, position angle, stacked $\text{S/N}$, $\text{S/N}_{\text{clip}}$, estimated $r$ or NIRCam magnitude, `gemini-decision-1` score, and MPC/SkyBoT match status) once archival runs complete, and embed diagnostic stamps from `../figures/`.*

---

## 4. Caveats & Open Follow-Up

* **Short-arc orbit degeneracy:** A single 2–6 hour sequence constrains the sky-plane angular rate $(\dot{\alpha}\cos\delta, \dot{\delta})$ and gives an approximate heliocentric distance $d$, but cannot uniquely determine orbital eccentricity or inclination without multi-night recovery.
* **Trailing loss for MBAs:** Fast-moving Main Belt Asteroids ($\sim 25\text{–}40''\,\text{hr}^{-1}$) can trail across multiple pixels within a single 120–300 s exposure, reducing point-source matched-filter efficiency compared with slower KBOs ($1\text{–}5''\,\text{hr}^{-1}$).
* **JWST parallax geometry:** JWST orbits the Sun–Earth L2 point rather than Earth's surface, so ephemeris cross-matching and opposition-rate conversions for NIRCam visits must use L2-centric geometry via JPL Horizons.

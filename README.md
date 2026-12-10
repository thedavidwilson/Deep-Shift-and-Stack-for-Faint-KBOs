# Deep Shift-and-Stack for Faint KBOs in Public DECam and JWST Fields

An astronomy research project searching public **NOIRLab Astro Data Archive (DECam)** and **MAST (JWST NIRCam)** deep-field imaging sequences for faint Kuiper Belt Objects ($r \sim 24\text{–}26$) and sub-kilometer Main Belt Asteroids using matched-filter shift-and-stack coaddition and multimodal Gemini vetting.

---

## Why This Matters (Plain-English Summary)

Beyond Neptune lies the Kuiper Belt, a vast ring of icy remnants left over from the formation of the Solar System. Bright Kuiper Belt Objects (KBOs) larger than 100 km are easy to spot in single telescope exposures, because they stand out clearly above the background sky noise. Smaller bodies (30–100 km across) and sub-kilometer Main Belt Asteroids (MBAs) are much fainter. In any single exposure, they sit at a signal-to-noise ratio (S/N) of roughly 1.5–2.5, buried in random sky noise.

If you simply stack 15 to 40 consecutive exposures on top of one another, stationary stars get brighter, while a moving Solar System object smears out and disappears. **Shift-and-stack** solves this problem. We shift each image along thousands of trial velocity vectors matching plausible outer Solar System orbits before coadding them. When a trial velocity matches a real KBO's motion across the sky, its faint light adds coherently across all frames, boosting the stacked S/N above 7.

Public archives already hold multi-hour ecliptic-crossing sequences from the Dark Energy Camera (DECam) on the Blanco 4 m telescope and deep JWST NIRCam visits (such as COSMOS-Web, JADES, and UNCOVER). Targeting 1 to 3 fields (~1–3 GB of calibrated images) keeps the full search and vetting workflow within a lightweight single-node pipeline. Because stacking thousands of trial velocities also creates false positives from cosmic-ray residuals, satellite streaks, and bad detector columns, we pair the shift-and-stack search with `gemini-embedding-2` and `gemini-decision-1` to score stacked candidate cutouts.

---

## Current Results

> *Two single-CCD DECam `VR` sequences from DEEP (`2019A-0337`, CCD `S29`) have been processed end-to-end, including a sub-arcsecond photometric ecliptic run (`2022-05-26`, `0.89"` FWHM, `MAGZERO = 31.42`, $\beta = +0.61^\circ$) searched across both KBO and Main Belt Asteroid velocity cones.*

* **Real moving-object detections (MBA cone, $24\text{–}46''\,\text{hr}^{-1}$, CCD `S29`):** **`6` unique sub-kilometer Main Belt Asteroid candidates** ($VR = 25.28\text{–}26.00$, $\text{S/N} = 7.20\text{–}11.41$) detected against **`0` false positives** in the prograde null-control cone (84 science vs. 84 null velocities; see [Results](docs/results.md))
* **6-CCD split-half KBO search ($1.5\text{–}5.0''\,\text{hr}^{-1}$, HDUs 1–6 / `S29, S30, S31, S25, S26, S27`, ~$0.17\,\text{deg}^2$ at $\beta = +0.61^\circ$):** Switching to end-cap split-half template subtraction eliminated slow-KBO self-subtraction (`18/24` real-sky synthetic KBOs recovered down to $VR = 26.25$ at `S/N = 8.3`). After raw unsubtracted first-half vs. second-half motion verification, visual inspection, and cross-night verification against `2022-05-26` repeat exposures, **`1` verified Classical KBO candidate** (`HDU 2 / S30 / sci_0000`: `RA = 214.8687°, Dec = -12.4453°`, rate `2.90'' hr⁻¹`, `S/N = 10.31`, `20/20` positive epochs, `VR ≈ 25.69`, **`-0.93σ` blank sky on `2022-05-26`**, independently recovered at `S/N = 7.96` / `20/20` frames using the external `2022-05-26` template) survived, while the `1` raw-motion null-control survivor (`HDU 3 / null_0008`) was visually identified as a bright-star halo residual.

---

## Explore the Project

* **[Detailed Results & Candidate Catalog](docs/results.md):** Candidate selection funnel, null-velocity control rates, injection-recovery completeness, and vetted candidate tables.
* **[Process & Pipeline](docs/process.md):** NOIRLab TAP and MAST query criteria, matched-filter shift-and-stack execution (KBMOD / JAX), and `model_router` AI vetting stages.
* **[The Science](docs/science.md):** Opposition angular velocities, matched-filter shift-and-stack statistics, size-frequency distributions, and false-positive systematics.
* **[Acronyms & Glossary](docs/acronyms.md):** Alphabetical guide to every astronomy, instrument, archive, and software acronym used in this repository.

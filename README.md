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
* **Confirmed faint KBO detection (`KBO0001` / `HDU 2 / S30 / sci_0000`):** Across 6 DECam CCDs (~$0.17\,\text{deg}^2$ at $\beta = +0.61^\circ$), our split-half search recovered a faint **`VR = 25.72`** (~35–38 AU, ~30–50 km) Kuiper Belt Object moving at **`3.28'' hr⁻¹`** ($\Delta\alpha\cos\delta = -3.14''\,\text{hr}^{-1}$, $\Delta\delta = +0.95''\,\text{hr}^{-1}$). Independent verification passed every check: **`-0.93σ` blank sky on `2022-05-26`**, **`S/N = 11.44` (`clipped = 10.94`, `30/30` positive frames)** across the full 30-frame (`1.20 hr`) arc using the independent `2022-05-26` external template, and **`S/N = 8.21` blind recovery** in the 10 unseen frames `20–29` ([30-frame verification](figures/kbo_sci0000_30frame_verification.png), [MPC 80-col astrometry](data/mpc_KBO0001_sci0000.obs)).

---

## Explore the Project

* **[Detailed Results & Candidate Catalog](docs/results.md):** Candidate selection funnel, null-velocity control rates, injection-recovery completeness, and vetted candidate tables.
* **[Process & Pipeline](docs/process.md):** NOIRLab TAP and MAST query criteria, matched-filter shift-and-stack execution (KBMOD / JAX), and `model_router` AI vetting stages.
* **[The Science](docs/science.md):** Opposition angular velocities, matched-filter shift-and-stack statistics, size-frequency distributions, and false-positive systematics.
* **[Acronyms & Glossary](docs/acronyms.md):** Alphabetical guide to every astronomy, instrument, archive, and software acronym used in this repository.

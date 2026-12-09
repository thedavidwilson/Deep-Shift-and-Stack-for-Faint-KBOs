# Deep Shift-and-Stack for Faint KBOs in Public DECam and JWST Fields

An astronomy research project searching public **NOIRLab Astro Data Archive (DECam)** and **MAST (JWST NIRCam)** deep-field imaging sequences for faint Kuiper Belt Objects ($r \sim 24\text{–}26$) and sub-kilometer Main Belt Asteroids using matched-filter shift-and-stack coaddition and multimodal Gemini vetting.

---

## Why This Matters (Plain-English Summary)

Beyond Neptune lies the Kuiper Belt, a vast ring of icy remnants left over from the formation of the Solar System. Bright Kuiper Belt Objects (KBOs) larger than 100 km are easy to spot in single telescope exposures, because they stand out clearly above the background sky noise. Smaller bodies (30–100 km across) and sub-kilometer Main Belt Asteroids (MBAs) are much fainter. In any single exposure, they sit at a signal-to-noise ratio (S/N) of roughly 1.5–2.5, buried in random sky noise.

If you simply stack 15 to 40 consecutive exposures on top of one another, stationary stars get brighter, while a moving Solar System object smears out and disappears. **Shift-and-stack** solves this problem. We shift each image along thousands of trial velocity vectors matching plausible outer Solar System orbits before coadding them. When a trial velocity matches a real KBO's motion across the sky, its faint light adds coherently across all frames, boosting the stacked S/N above 7.

Public archives already hold multi-hour ecliptic-crossing sequences from the Dark Energy Camera (DECam) on the Blanco 4 m telescope and deep JWST NIRCam visits (such as COSMOS-Web, JADES, and UNCOVER). Targeting 1 to 3 fields (~1–3 GB of calibrated images) keeps the full search and vetting workflow within a lightweight single-node pipeline. Because stacking thousands of trial velocities also creates false positives from cosmic-ray residuals, satellite streaks, and bad detector columns, we pair the shift-and-stack search with `gemini-embedding-2` and `gemini-decision-1` to score stacked candidate cutouts.

---

## Current Results

> *Two single-CCD DECam `VR` pilot sequences from DEEP (`2019A-0337`, CCD `S29`) have been processed end-to-end: one cloudy-night diagnostic run (`2021-05-07`) and one sub-arcsecond photometric ecliptic run (`2022-05-26`, `0.89"` FWHM, `MAGZERO = 31.42`, $\beta = +0.61^\circ$).*

* **Photometric sequence processed:** DEEP `2019A-0337` (`2022-05-26`, `RA=214.95°, Dec=-13.30°`, $\beta = +0.61^\circ$, `25` aligned 120 s `VR` frames, `0.99 hr` span, `FWHM = 3.40 px` / `0.89"`, `MAGZERO = 31.42`)
* **Null-control calibration ($\text{S/N} \ge 7.0$):** `0` false positives in the prograde null-velocity control cone (`0` science, `0` null-control across the $0.020\,\text{deg}^2$ unmasked single-CCD footprint, consistent with expected KBO sky density of $\sim 0.3\text{–}0.6$ objects per CCD at $VR < 25.8$)
* **Real-sky synthetic KBO depth achieved:** Injected moving PSF sources at **$VR = 25.74$** and **$VR = 25.54$** were recovered at **`S/N = 12.2`** directly on the real 25-frame DECam sky cube (see [Results](docs/results.md))
* **Next expansion:** Expand from 1 CCD (`0.02 deg²`) to 5–10 CCDs of `2022-05-26` (expecting 3–6 real $VR \sim 24\text{–}26$ KBOs) and search the MBA velocity cone ($25\text{–}45''\,\text{hr}^{-1}$) on the already-downloaded `S29` frames.

---

## Explore the Project

* **[Detailed Results & Candidate Catalog](docs/results.md):** Candidate selection funnel, null-velocity control rates, injection-recovery completeness, and vetted candidate tables.
* **[Process & Pipeline](docs/process.md):** NOIRLab TAP and MAST query criteria, matched-filter shift-and-stack execution (KBMOD / JAX), and `model_router` AI vetting stages.
* **[The Science](docs/science.md):** Opposition angular velocities, matched-filter shift-and-stack statistics, size-frequency distributions, and false-positive systematics.
* **[Acronyms & Glossary](docs/acronyms.md):** Alphabetical guide to every astronomy, instrument, archive, and software acronym used in this repository.

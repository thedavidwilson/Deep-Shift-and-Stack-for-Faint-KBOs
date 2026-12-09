# Deep Shift-and-Stack for Faint KBOs in Public DECam and JWST Fields

An astronomy research project searching public **NOIRLab Astro Data Archive (DECam)** and **MAST (JWST NIRCam)** deep-field imaging sequences for faint Kuiper Belt Objects ($r \sim 24\text{–}26$) and sub-kilometer Main Belt Asteroids using matched-filter shift-and-stack coaddition and multimodal Gemini vetting.

---

## Why This Matters (Plain-English Summary)

Beyond Neptune lies the Kuiper Belt, a vast ring of icy remnants left over from the formation of the Solar System. Bright Kuiper Belt Objects (KBOs) larger than 100 km are easy to spot in single telescope exposures, because they stand out clearly above the background sky noise. Smaller bodies (30–100 km across) and sub-kilometer Main Belt Asteroids (MBAs) are much fainter. In any single exposure, they sit at a signal-to-noise ratio (S/N) of roughly 1.5–2.5, buried in random sky noise.

If you simply stack 15 to 40 consecutive exposures on top of one another, stationary stars get brighter, while a moving Solar System object smears out and disappears. **Shift-and-stack** solves this problem. We shift each image along thousands of trial velocity vectors matching plausible outer Solar System orbits before coadding them. When a trial velocity matches a real KBO's motion across the sky, its faint light adds coherently across all frames, boosting the stacked S/N above 7.

Public archives already hold multi-hour ecliptic-crossing sequences from the Dark Energy Camera (DECam) on the Blanco 4 m telescope and deep JWST NIRCam visits (such as COSMOS-Web, JADES, and UNCOVER). Targeting 1 to 3 fields (~1–3 GB of calibrated images) keeps the full search and vetting workflow within a lightweight single-node pipeline. Because stacking thousands of trial velocities also creates false positives from cosmic-ray residuals, satellite streaks, and bad detector columns, we pair the shift-and-stack search with `gemini-embedding-2` and `gemini-decision-1` to score stacked candidate cutouts.

---

## Current Results

> *Pilot run completed on 1 single-CCD DECam `VR` sequence from DEEP (`2019A-0337`, 2021-05-07, CCD `S29`, $\beta = +2.32^\circ$). Full photometric-night multi-CCD runs and live Gemini API vetting (requires `GEMINI_API_KEY`) are queued next.*

* **Pilot field processed:** DEEP `2019A-0337` (2021-05-07, `RA=218.95°, Dec=-12.81°`, $\beta = +2.32^\circ$, CCD `S29`)
* **Exposures stacked:** `19` aligned 120 s `VR` frames (`0.79 hr` span; 1 outlier pointing dropped automatically)
* **Null-control calibration ($\text{S/N} \ge 7.0$):** Tightening static-star masking (`5σ` + `3.5σ` temporal scatter, 8 px dilation) and epoch consistency (`pos_epoch_frac >= 0.65`, `median_epoch_snr >= 0.90`) reduced false-positive dipoles from `135` to `0` (`0` science, `0` null-control; mid-sequence clouds dropped `MAGZERO` from `28.8` to `25.2` on this night)
* **Real-sky synthetic KBO recovery:** `3/3` injected moving PSF sources recovered at single-frame $\text{S/N} \ge 2.0$ (`S/N = 9.21, 11.15, 13.07`; see [Results](docs/results.md))

---

## Explore the Project

* **[Detailed Results & Candidate Catalog](docs/results.md):** Candidate selection funnel, null-velocity control rates, injection-recovery completeness, and vetted candidate tables.
* **[Process & Pipeline](docs/process.md):** NOIRLab TAP and MAST query criteria, matched-filter shift-and-stack execution (KBMOD / JAX), and `model_router` AI vetting stages.
* **[The Science](docs/science.md):** Opposition angular velocities, matched-filter shift-and-stack statistics, size-frequency distributions, and false-positive systematics.
* **[Acronyms & Glossary](docs/acronyms.md):** Alphabetical guide to every astronomy, instrument, archive, and software acronym used in this repository.

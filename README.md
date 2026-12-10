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

* **Real moving-object detections (`MBA0001`–`MBA0006`, CCD `S29`):** **`6/6` uncataloged sub-kilometer Main Belt Asteroids** ($VR = 25.13\text{–}25.96$, 15-frame discovery vs. `0` null-control false positives) blindly verified across all **71 frames (`2.89 hr`, $\text{S/N} = 13.04\text{–}22.61$, `87%–97%` positive epochs, `0.000''–0.407''` 5-epoch RMS)** using the independent `2022-05-26` template, cleared against **JPL `sb_ident.api`** (`W84`, `V ≤ 28`, nearest known asteroid `65.23''–278.29''` away), and **submitted live to the IAU Minor Planet Center** (Submission ID `2026-12-10T14:38:01.663_0000COXM`, status `valid`, 0 warnings/errors; [verification figure](figures/mba_s29_verification.png), [MPC ADES PSV](data/MBA_S29_W84.psv), [Results](docs/results.md))
* **Uncataloged faint KBO #1 (`KBO0001` / `HDU 2 / S30 / sci_0000`):** Across 6 DECam CCDs (~0.17 deg² at $\beta = +0.61^\circ$), our split-half search recovered a faint **`VR = 25.92`** (~36–39 AU, ~25–45 km) Kuiper Belt Object moving at **`3.213'' hr⁻¹`** ($\Delta\alpha\cos\delta = -3.070''\,\text{hr}^{-1}$, $\Delta\delta = +0.948''\,\text{hr}^{-1}$). Extending across the full **`71`-exposure (`2.89 hr`, `9.28''` / `35.3 px` motion)** arc using the completely independent `2022-05-26` external sky template confirmed **`S/N = 14.40` (`clipped = 14.03`)**, **`1.06σ` stationary `(0,0)` vs. `14.40σ` moving**, **`69/71` positive frames (`97.2%`)**, **`-0.93σ` blank sky on `2022-05-26`**, detection in **all 7/7 independent 10-frame sub-stacks**, **`0.199''` empirical astrometric RMS**, and **`0` matches in JPL Small-Body Identification (`W84`, `V ≤ 28`)**. Published on Skydex at **[skydex.org/decam-deep-kbo0001](https://skydex.org/decam-deep-kbo0001)** and **submitted to the IAU Minor Planet Center** (Submission ID `2026-12-10T03:55:07.779_0000COSp`, status `valid`, 0 warnings/errors; [71-frame verification](figures/kbo_kbo0001_71frame_verification.png), [MPC ADES PSV](data/KBO0001_W84.psv)).
* **Uncataloged faint KBO #2 (`KBO0002` / `HDU 1 / S29 / sci_0003`):** Second confirmed faint **`VR = 25.83`** (~48–52 AU, ~35–60 km) outer-Classical KBO moving at **`2.295'' hr⁻¹`** ($\Delta\alpha\cos\delta = -2.233''\,\text{hr}^{-1}$, $\Delta\delta = +0.532''\,\text{hr}^{-1}$) across the full **`71`-exposure (`2.89 hr`, `6.63''` / `25.2 px` motion)** arc: **`S/N = 13.23` (`clipped = 12.83`)**, **`-0.93σ` stationary `(0,0)` vs. `13.23σ` moving**, **`60/71` positive frames (`84.5%`)**, **`+1.07σ` blank sky on `2022-05-26`**, **`0.398''` RMS**, and **`0` matches within `62''` in JPL `sb_ident.api` (`W84`, `V ≤ 28`)**. **Submitted live to the IAU Minor Planet Center** (Submission ID `2026-12-10T13:44:05.749_0000COX9`, status `valid`, 0 warnings/errors) and opened on Skydex ([PR #110](https://github.com/macrogrants/skydex/pull/110); [71-frame verification](figures/kbo_kbo0002_71frame_verification.png), [MPC ADES PSV](data/KBO0002_W84.psv)). *(Secondary HDU 1 candidate `sci_0005` was cleanly rejected by the stationary test: `11.69σ` stationary vs. `9.75σ` moving.)*

---

## Explore the Project

* **[Detailed Results & Candidate Catalog](docs/results.md):** Candidate selection funnel, null-velocity control rates, injection-recovery completeness, and vetted candidate tables.
* **[Process & Pipeline](docs/process.md):** NOIRLab TAP and MAST query criteria, matched-filter shift-and-stack execution (KBMOD / JAX), and `model_router` AI vetting stages.
* **[The Science](docs/science.md):** Opposition angular velocities, matched-filter shift-and-stack statistics, size-frequency distributions, and false-positive systematics.
* **[Acronyms & Glossary](docs/acronyms.md):** Alphabetical guide to every astronomy, instrument, archive, and software acronym used in this repository.

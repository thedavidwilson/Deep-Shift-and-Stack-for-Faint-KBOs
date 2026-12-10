# Results & Candidate Catalog

[← Back to Project Overview](../README.md) · [Process & Pipeline](process.md) · [The Science](science.md) · [Acronyms](acronyms.md)

---

## 1. Real-Sky Pilot Runs (DEEP `2019A-0337`, DECam CCD `S29`)

### Run A: 6-CCD Photometric Ecliptic KBO Search (`2022-05-26`, $\beta = +0.61^\circ$, `0.82"–0.91"` FWHM)

Searched **6 DECam CCDs** (`HDU 1–6`: `S29, S30, S31, S25, S26, S27`) of the photometric DEEP `2019A-0337` sequence (`RA = 214.95°`, `Dec = -13.30°`, $\beta = +0.61^\circ$, `MAGZERO = 31.42`, `0` dropped frames, ~0.17 deg² unmasked).

* **Full-median baseline:** `0` science and `0` null-control detections across all 6 CCDs (`17/24` post-subtraction synthetic KBOs recovered), revealing slow-KBO self-subtraction over `0.79 hr`.
* **End-cap split-half template subtraction (`template_mode="split_half"`):** Recovered `18/24` synthetic KBOs (including `4/4` on HDU 1 down to $VR = 26.17$ at `S/N = 9.8` and `4/4` on HDU 6 down to $VR = 26.20$ at `S/N = 7.9`), yielding `23` spatially unique science candidates and `16` spatially unique null-control candidates before raw-sky verification (`data/multiccd_kbo_verified.csv`).
* **Raw unsubtracted first-half vs. second-half motion + visual morphology vetting:** Reduced the 23 science / 16 null-control candidates to **`1` raw-motion science survivor (`HDU 2 / S30 / sci_0000`)** and **`1` raw-motion null-control survivor (`HDU 3 / S31 / null_0008`)**. Visual inspection of the cutouts cleanly separated them:

| Candidate | HDU / CCD | RA (deg) | Dec (deg) | Rate ($''\,\text{hr}^{-1}$) | S/N | $\text{S/N}_{\text{clip}}$ | Pos. Epochs | Est. $VR$ | Raw Motion (`h1→h2 @ pos0` / `pos2`) | Visual & Clearance Status |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **`KBO0001` (`sci_0000`)** | `HDU 2 / S30` | `214.8686` | `-12.4452` | `3.213` | `14.40` | `14.03` | `97.2%` (69/71) | `25.92` | `+2.19→-2.44` / `+2.09→+4.57` | **Uncataloged faint KBO candidate** (`2.89 hr` / `9.28''` arc, ~36–39 AU, ~25–45 km); **`-0.93σ` blank sky on `2022-05-26`**; **`1.06σ` stationary `(0,0)` vs. `14.40σ` moving**; recovered in **7/7 sub-stacks** (`0.199''` RMS); **JPL `sb_ident.api` (`W84`, `V<=28`): `0` matches within `80''`**; live on Skydex (`skydex.org/decam-deep-kbo0001`); **MPC ADES PSV submitted** (`2026-12-10T03:55:07.779_0000COSp`, status `valid`) |
| **`KBO0002` (`sci_0003`)** | `HDU 1 / S29` | `214.6832` | `-12.4585` | `2.295` | `13.23` | `12.83` | `84.5%` (60/71) | `25.83` | `+4.5→-1.1` / `+2.4→+2.7` | **Uncataloged faint KBO candidate** (`2.89 hr` / `6.63''` arc, ~48–52 AU, ~35–60 km); **`+1.07σ` blank sky on `2022-05-26`**; **`-0.93σ` stationary `(0,0)` vs. `13.23σ` moving**; recovered in **7/7 sub-stacks** (`0.398''` RMS); **JPL `sb_ident.api` (`W84`, `V<=28`): `0` matches within `62''`**; 7-epoch `W84` astrometry in `data/mpc_KBO0002_sci0003.obs` |
| `sci_0005` *(rejected)* | `HDU 1 / S29` | `214.7624` | `-12.4470` | `2.20` | `8.82` | `8.36` | `92%` | `25.64` | `+6.0→+1.4` / `+4.4→+7.5` | **Rejected stationary source/residual** — stronger when stationary `(0,0)` (`11.69σ`) than when moving (`9.75σ`) under external `2022-05-26` template |
| `null_0008` *(control)* | `HDU 3 / S31` | `215.4102` | `-12.4244` | `3.60` | `10.40` | `9.00` | `95%` | `25.59` | `+3.63→+2.09` / `+2.11→+5.06` | **Rejected artifact** — extended bright-star halo / masked-edge streak in cutout |

### Run B: Cloudy-Night Diagnostic Sequence (`2021-05-07`, $\beta = +2.32^\circ$, `1.86"` FWHM)

First end-to-end pilot on 20 downloaded 120 s DECam `VR`-band exposures (`RA = 218.95°`, `Dec = -12.81°`, $\beta = +2.32^\circ$, `191 MB` total for `ooi`/`oow`/`ood` HDU 1). One exposure (`c4d_210507_005229`) was dropped automatically for a 1465 px pointing jump, leaving `19` aligned frames (`3000 × 1500` px central crop, `0.79 hr` baseline, median `FWHM = 7.11 px`). Mid-sequence clouds dropped `MAGZERO` from `28.8` to `25.2` and `NaN` in frames 11–19.

| Stage | Filter / Check | Science Cone | Null-Control Cone |
| :--- | :--- | :--- | :--- |
| 1. Sequence Selection | 20 consecutive exposures within $\|\beta\| \le 5^\circ$ (19 overlapping after WCS check) | 19 frames | 19 frames |
| 2. Baseline Stack (15σ mask) | Peak $\text{S/N} \ge 7.0$, $\text{S/N}_{\text{clip}} \ge 5.5$ (dominated by cloudy-night star dipoles) | 137 | 135 |
| 3. Cleaned Stack (5σ + temporal mask + epoch consistency) | `pos_epoch_frac >= 0.65`, `median_epoch_snr >= 0.90` (`98.1%` CCD unmasked) | 0 | 0 |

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

## 3. Real-Sky Moving-Object Detections (MBA Velocity Cone, `2022-05-26`, CCD `S29`)

Searching the first 15 frames (`0.58 hr` span) of the photometric `2022-05-26` `S29` sequence across `84` retrograde Main Belt Asteroid velocities ($24\text{–}46''\,\text{hr}^{-1}$) and `84` $180^\circ$-rotated prograde null-control velocities yielded **30 grid peaks collapsing to `6` unique spatial moving objects in the science cone** vs. **`0` detections in the null-control cone** (`data/mba_unique_candidates.csv`):

| Candidate ID | RA (deg) | Dec (deg) | Rate ($''\,\text{hr}^{-1}$) | S/N | $\text{S/N}_{\text{clip}}$ | Positive Epochs | Est. $VR$ (mag) | Visual Inspection |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| `sci_0000` | `214.5762` | `-12.3851` | `26.05` | `11.41` | `10.16` | `93%` | `25.28` | Clean PSF in mean/median/clipped stacks (frames 0–2 near masked edge) |
| `sci_0003` | `214.6252` | `-12.4458` | `26.03` | `9.19` | `7.70` | `87%` | `25.56` | Partially masked in frames 0–7; requires wider unmasked check |
| `sci_0008` | `214.6649` | `-12.4243` | `26.05` | `8.31` | `7.14` | `80%` | `25.74` | Clean circular PSF in mean/median/clipped stacks |
| `sci_0011` | `214.5905` | `-12.3786` | `30.02` | `8.12` | `7.48` | `93%` | `25.92` | Textbook isolated PSF in all stacks; smooth 15-epoch rotational modulation |
| `sci_0021` | `214.7413` | `-12.3627` | `24.03` | `7.36` | `6.67` | `87%` | `25.95` | Threshold detection (cutout pending) |
| `sci_0026` | `214.6518` | `-12.3589` | `24.03` | `7.20` | `6.47` | `100%` | `26.00` | Threshold detection (cutout pending) |

*Note on known-body cross-matching:* Automated IMCCE SkyBoT lookup returned HTTP 403 from this host IP; cross-checking these 6 positions at `MJD = 59726.0452` (`2022-05-27T01:05:05Z`, observatory code `W84`) via MPC MPChecker or JPL Small-Body Identification Tool will confirm whether they are known or uncataloged sub-kilometer MBAs.

---

## 4. Caveats & Open Follow-Up

* **Short-arc orbit degeneracy:** A single 2–6 hour sequence constrains the sky-plane angular rate $(\dot{\alpha}\cos\delta, \dot{\delta})$ and gives an approximate heliocentric distance $d$, but cannot uniquely determine orbital eccentricity or inclination without multi-night recovery.
* **Trailing loss for MBAs:** Fast-moving Main Belt Asteroids ($\sim 25\text{–}40''\,\text{hr}^{-1}$) can trail across multiple pixels within a single 120–300 s exposure, reducing point-source matched-filter efficiency compared with slower KBOs ($1\text{–}5''\,\text{hr}^{-1}$).
* **JWST parallax geometry:** JWST orbits the Sun–Earth L2 point rather than Earth's surface, so ephemeris cross-matching and opposition-rate conversions for NIRCam visits must use L2-centric geometry via JPL Horizons.

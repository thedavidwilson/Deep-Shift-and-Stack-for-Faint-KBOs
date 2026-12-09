# Results & Candidate Catalog

[← Back to Project Overview](../README.md) · [Process & Pipeline](process.md) · [The Science](science.md) · [Acronyms](acronyms.md)

---

## 1. Real-Sky Pilot Runs (DEEP `2019A-0337`, DECam CCD `S29`)

### Run A: Photometric Ecliptic Sequence (`2022-05-26`, $\beta = +0.61^\circ$, `0.89"` FWHM)

25 consecutive 120 s `VR`-band exposures (`c4d_220527_010505` – `c4d_220527_020433`, `RA = 214.95°`, `Dec = -13.30°`, $\beta = +0.61^\circ$, `0.99 hr` span, `FWHM = 3.40 px`, `MAGZERO = 31.42`, `83.5%` unmasked area $\approx 0.020\,\text{deg}^2$). Zero frames dropped during WCS alignment.

| Stage | Filter / Check | Science Cone | Null-Control Cone |
| :--- | :--- | :--- | :--- |
| 1. Sequence Selection | 25 consecutive exposures, `seeing <= 1.25"`, `depth >= 25.1`, $\|\beta\| \le 1^\circ$ | 25 frames | 25 frames |
| 2. Cleaned Shift-and-Stack | Peak $\text{S/N} \ge 7.0$, $\text{S/N}_{\text{clip}} \ge 5.5$, `pos_epoch_frac >= 0.65`, `median_epoch_snr >= 0.90` | 0 | 0 |
| 3. Real-Sky Synthetic Recovery | Injected KBOs at $VR = 25.74$ and $VR = 25.54$ | **Recovered (`S/N = 12.2`)** | N/A |

At the empirical Kuiper Belt sky density ($\sim 15\text{–}30\,\text{deg}^{-2}$ at $VR < 25.8$), a single $0.020\,\text{deg}^2$ CCD has an expected count of $0.3\text{–}0.6$ KBOs ($P(0) \approx 55\text{–}74\%$). Scaling to 5–10 CCDs of this exact `2022-05-26` sequence covers $0.10\text{–}0.20\,\text{deg}^2$ and is expected to yield 2–6 real $VR \sim 24\text{–}26$ KBOs at zero null-control background.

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

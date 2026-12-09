# Results & Candidate Catalog

[← Back to Project Overview](../README.md) · [Process & Pipeline](process.md) · [The Science](science.md) · [Acronyms](acronyms.md)

---

## 1. Real-Sky Pilot Runs (DEEP `2019A-0337`, DECam CCD `S29`)

### Run A: 6-CCD Photometric Ecliptic KBO Search (`2022-05-26`, $\beta = +0.61^\circ$, `0.82"–0.91"` FWHM)

Searched **6 DECam CCDs** (`HDU 1–6`: `S29, S30, S31, S25, S26, S27`) of the photometric DEEP `2019A-0337` sequence (`RA = 214.95°`, `Dec = -13.30°`, $\beta = +0.61^\circ$, `MAGZERO = 31.42`, `0` dropped frames). Total unmasked footprint: **$\approx 0.17\,\text{deg}^2$**.

| HDU / CCD | Frames | Span (hr) | FWHM (px) | Unmasked | Synthetic KBO Recovery ($VR$, S/N) | Science ($\text{S/N}\ge 7$) | Null-Control |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| `HDU 1 / S29` | 25 | 0.99 | 3.40 | 83.5% | `2/4` (`25.74` @ 12.2, `25.54` @ 12.2) | 0 | 0 |
| `HDU 2 / S30` | 20 | 0.79 | 3.31 | 84.0% | `3/4` (`26.06` @ 7.9, `25.82` @ 9.3, `25.62` @ 13.2) | 0 | 0 |
| `HDU 3 / S31` | 20 | 0.79 | 3.45 | 81.9% | `3/4` (`26.29` @ 7.7, `25.98` @ 8.3, `25.54` @ 11.4) | 0 | 0 |
| `HDU 4 / S25` | 20 | 0.79 | 3.24 | 83.2% | `3/4` (`26.09` @ 8.5, `25.85` @ 9.5, `25.65` @ 11.6) | 0 | 0 |
| `HDU 5 / S26` | 20 | 0.79 | 3.13 | 84.8% | `3/4` (`26.12` @ 7.4, `25.88` @ 10.6, `25.68` @ 12.6) | 0 | 0 |
| `HDU 6 / S27` | 20 | 0.79 | 3.30 | 82.0% | `3/4` (`26.04` @ 7.5, `25.80` @ 10.3, `25.60` @ 13.4) | 0 | 0 |
| **Total (6 CCDs)** | — | — | — | **~$0.17\,\text{deg}^2$** | **`17/24` recovered (down to $VR = 26.29$)** | **0** | **0** |

*Diagnostic note on KBO self-subtraction:* Across $0.17\,\text{deg}^2$ with zero null-control false positives (`0/108` null velocity runs), `0` KBOs is statistically plausible ($\langle N \rangle \approx 0.9\text{–}1.7$ at $VR \lesssim 25.8$), **and** we identified a systematic sensitivity loss for slow KBOs: over a `0.79 hr` span, a $2.0''\,\text{hr}^{-1}$ KBO moves only $6.0\,\text{px}$ ($\approx 1.8\times\text{FWHM}$), so subtracting the full-sequence median template partially self-subtracts real slow KBOs (whereas post-subtraction synthetic injections and fast MBAs moving $\sim 60\,\text{px}$ are unaffected). Upgrading `src/preprocess.py` to **split-half template subtraction** (subtracting the second-half median from first-half frames and vice versa, propagating the $1 + \pi/(2 N_{\text{half}})$ variance factor) eliminates slow-KBO self-subtraction cleanly without extra downloads.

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

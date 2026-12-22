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

### Run A2: 10-CCD Scaling Extension (`HDUs 7–10`: `S28, S20, S21, S22`)

Extended the `2019A-0337` (`2022-05-26/27`, `20` discovery frames / `0.79 hr`, `3.10–3.30 px` FWHM, `MAGZERO = 31.42`) `split_half` KBO search across **4 additional DECam CCDs (`HDU 7–10`: `S28, S20, S21, S22`)**, bringing the searched `2019A-0337` footprint to **10 CCDs (~0.28 deg² nominal)**:

* **Discovery & null control (`HDU 7–10`):** Recovered `13/16` injected synthetic KBOs (`3/4` on `S28` down to $VR = 25.89$, `3/4` on `S20` down to $VR = 25.90$, `3/4` on `S21` down to $VR = 25.95$, `4/4` on `S22` down to $VR = 26.27$), yielding `20` clustered science peaks (`16` across `4` spatial locations on `HDU 7 / S28`, `1` on `HDU 8 / S20`, `0` on `HDU 9 / S21`, `3` on `HDU 10 / S22`) vs. **`0` null-control peaks** (`data/multiccd_kbo_hdu7_10_candidates.csv`, `data/multiccd_kbo_hdu8_10_candidates.csv`).
* **Raw-sky motion (`h1 → h2`) & `71`-frame Gate A/B verification (`HDU 7 / S28`):** Three `HDU 7` clusters (`sci_0000`, `sci_0001`, `sci_0009`) showed positive `h1 → h2` motion (`split_mov_snr = 7.67–9.56` vs. `split_stat_snr < 0`), while `hdu7_sci_0013`, `hdu8_sci_0000`, and `hdu10_sci_0001` dropped to `3.94–4.48`. Fetching all `71` `2022-05-26/27` exposures (`data/photometric_manifest_hdu7_71f.csv`) plus `3` dark `2022-05-25` external-template exposures (`data/recovery_20220525_hdu7_manifest.csv`) and calibrating `N = 470` blank tracks (`sigma_emp = 1.841`, `mean_z = -0.208`) on the `51` completely unseen held-out frames yielded:
  * **`KBO0003` (`HDU 7 / S28 / sci_0000`):** `RA = 215.5428°`, `Dec = -12.5781°`, `71`-frame refined `VR = 25.86`, `rate = 2.630'' hr⁻¹` (`S/N = 15.52`, `clip = 15.13`, `7/7` sub-stacks, `0.468''` total RMS; `36.6 AU` circular, `30.0–44.6 AU` bound, solar elongation `151.92°`). Passed **Gate A (`PASS`)** on `51/51` valid unseen frames with `z_raw = 9.38`, **`z_cal = 5.09`**, and **`min_z_lobo_cal = 3.88`** (`lobo = [4.92, 4.94, 5.08, 3.93, 3.88]`), `0.29σ` blank sky on `2022-05-25`, and **`0` JPL `sb_ident.api` matches (`V <= 28`)** within `0.05°` (nearest known MBA `102.8''` away). Packaged in [MPC ADES PSV](data/KBO0003_W84.psv) ([71-frame verification](figures/kbo_kbo0003_71frame_verification.png)), submitted to MPC (`2026-12-11T04:07:31.809_0000COce`, ADES `valid`), and opened on Skydex ([PR #271](https://github.com/macrogrants/skydex/pull/271)). *(Note: MPC `W84` archival submissions — including `KBO0001` Tracklet `000000Itd860` and `KBO0002` Tracklet `000000ItfqB0` — require SARC approval via DECam `W84` contact / SARC Chair Tyler Linder.)*
  * **Secondary `HDU 7` candidates:** `sci_0001` (`VR ~ 25.69`, `49/51` unseen frames, `z_raw = 9.09`, **`z_cal = 4.93`**, `min_z_lobo_cal = 3.65`, `-1.76σ` on `2022-05-25`, nearest JPL match `144.1''`) and `sci_0009` (`VR ~ 26.01`, `50/51` unseen frames, `z_raw = 8.38`, **`z_cal = 4.55`**, `min_z_lobo_cal = 2.92`, `+1.53σ` on `2022-05-25`, nearest JPL match `116.0''`) fall just below the strict `5σ` Gate A bar and are retained as sub-threshold candidates.

### Run A2b: True Two-Night Linked KBO (`KBO0004`, `2022-05-25 N24` → `2022-05-26 S25`)

Searched `20` frames of the overlapping `2022-05-25` DEEP pointing (`RA = 213.75°`, `Dec = -11.96°`, `HDU 55 / N24`, centered `0.095°` from `2022-05-26 HDU 4 / S25`, `data/n24_kbo_mba_candidates.csv`), yielding `26` science vs. `11` null KBO clusters (`14` science vs. `0` null MBA clusters). Cross-matching `+24 hr` tracks onto our cached `71`-frame `2022-05-26 HDU 4 / S25` cube (`data/n24_to_may26_links.csv`) cleanly recovered **`KBO0004` (`N24_KBO_00`)** across two independent nights and two independent CCDs:

* **`KBO0004` (`N24 → S25`, `26.93 hr` two-night arc):** Discovered on `2022-05-25 N24` at `S/N = 9.49` (`214.4567°, -12.5886°`) and blindly recovered `24 hr` later on `71` completely unseen `2022-05-26 S25` frames (`peak_snr = 16.45`, **`z_cal = 12.48`** with `sigma_emp = 1.319` at `10.04''` from the coarse-grid prediction). Refined `71`-frame `S25` fit: **`S/N = 18.67`** (`-1.38σ` stationary), `VR = 25.54`, `rate = 2.801'' hr⁻¹` (`pos = 214.439386°, -12.579839°`), `10/10` positive sub-stacks (`3/3` on `N24`: `4.62, 3.95, 7.25`; `7/7` on `S25`: `7.96, 7.65, 8.45, 8.83, 6.32, 5.24, 3.29`), joint `26.93 hr` linear RMS `(0.879'', 0.281'')` and quadratic RMS `(0.643'', 0.246'')`. Solar elongation `150.98°`, circular `37.6 AU`, bound `30.8–45.9 AU`.
* **JPL, Live MPC & Skydex Clearance:** **`0` JPL `sb_ident.api` (`V <= 28`) matches** within `96.62''` (`2022-05-25`) or `151.2''` (`2022-05-26`). Exported as `10` epochs in [`data/KBO0004_2night_W84.psv`](../data/KBO0004_2night_W84.psv), dry-run validated on MPC `/submit_psv_test` (`2026-12-13T04:32:03.197_000012u8`, `valid`), submitted live to MPC `/submit_psv` (**`2026-12-13T04:43:25.386_0000COxX`**, Submission Status API `accepted: true`, `fault_events: []`; pending SARC `W84` review), and opened on Skydex ([PR #1056](https://github.com/macrogrants/skydex/pull/1056)).
* **Remaining `May 25 ↔ May 26` overlap pairs (`N19 ↔ S29` & `N28 ↔ S20`):** Repeating the same `20`-frame search on `2022-05-25` `HDU 50 / N19` (`15` KBO, `10` MBA vs. `0` null MBAs) and `HDU 59 / N28` (`12` KBO, `2` MBA vs. `0` null MBAs; `28` unique spatial candidates, `data/n19_n28_kbo_mba_candidates.csv`) yielded `9` `+24 hr` overlapping trajectories on cached `2022-05-26` `S29` (`1`) and `S20` (`8`), all scoring `peak_snr = 3.66–5.27` (`z_cal = 2.89–3.83`, highest `N28_KBO_00` at `z_cal = 3.83 @ 3.21''`, `data/n19_n28_to_may26_links.csv`)—yielding `0` additional `>= 5σ` two-night links.

### Run A3: 10-CCD MBA Velocity-Cone Scaling (`HDU 2–10`: `S30, S31, S25, S26, S27, S28, S20, S21, S22`)

Scaled the `15`-frame (`0.58 hr`, `24–46'' hr⁻¹`) MBA shift-and-stack search (`mode="mba"`, `84` science + `84` null velocities per CCD) across `HDU 2–10` (`data/multiccd_mba_candidates.csv`):

* **Clean CCD yield (`8/9` CCDs with `0` null-control peaks):** `HDU 2, 4, 5, 6, 7, 8, 9, 10` produced `105` clustered science peaks (`33` spatially unique MBA candidates, `S/N = 7.01–11.81`, `VR = 25.35–26.02`) vs. **`0` null-control peaks** (`HDU 3 / S31` had `58` science / `856` null peaks from a bright-star/streak artifact and was excluded).
* **JPL `sb_ident.api` clearance (`V <= 28`):** **`33/33`** unique candidates on the 8 clean CCDs are clear of known JPL small bodies (`nearest known asteroid 44.4''–340.9''` away; `data/multiccd_mba_jpl_clearance.csv`).
* **`56`-frame Gate A/B verification & ADES PSV export (`HDU 2 / S30` & `HDU 7 / S28`):** Evaluating the `5` `HDU 2` and `5` `HDU 7` candidates across `56` unseen frames (`N = 466` blank tracks on `HDU 2`: `sigma_emp = 1.107`; `N = 456` on `HDU 7`: `sigma_emp = 1.082`) yielded **`5` additional strict Gate A `PASS` sub-km MBAs** (`MBA0007`–`MBA0011`, bringing the total `71`-frame Gate A-verified MBA tally across `S29, S30, S28` to **`11`**), all packaged in **`5`-epoch (`14`-frame sub-stack) `0.20"` RMS** ADES PSV ([MBA_S30_S28_W84.psv](data/MBA_S30_S28_W84.psv), [mba_s30_s28_cleared_catalog.csv](data/mba_s30_s28_cleared_catalog.csv)) and submitted live to the MPC (`2026-12-11T16:27:49.170_0000COiS`, ADES status `valid`, pending `W84` SARC review):
  * **`MBA0007` (`HDU 2 / sci_0000`):** `71f S/N = 21.49` (`clip = 21.02`, `VR = 25.47`, `24.02'' hr⁻¹`, `0.20''` RMS, `5/5` sub-stacks); `49` unseen frames, `z_raw = 19.52`, **`z_cal = 17.63`**, `min_z_lobo_cal = 13.90` (**Gate A `PASS`**, nearest JPL `95.6''`).
  * **`MBA0008` (`HDU 2 / sci_0003`):** `71f S/N = 18.62` (`clip = 18.19`, `VR = 25.62`, `30.43'' hr⁻¹`, `0.20''` RMS, `5/5` sub-stacks); `49` unseen frames, `z_raw = 6.92`, **`z_cal = 6.25`**, `min_z_lobo_cal = 4.26` (**Gate A `PASS`**, nearest JPL `103.1''`).
  * **`MBA0009` (`HDU 2 / sci_0012`):** `71f S/N = 13.86` (`clip = 13.46`, `VR = 26.02`, `26.92'' hr⁻¹`, `0.20''` RMS, `5/5` sub-stacks); `56` unseen frames, `z_raw = 5.86`, **`z_cal = 5.29`**, `min_z_lobo_cal = 3.31` (**Gate A `PASS`**, nearest JPL `77.8''`).
  * **`MBA0010` (`HDU 2 / sci_0015`):** `71f S/N = 12.46` (`clip = 12.03`, `VR = 26.12`, `24.38'' hr⁻¹`, `0.20''` RMS, `5/5` sub-stacks); `51` unseen frames, `z_raw = 7.80`, **`z_cal = 7.05`**, `min_z_lobo_cal = 4.66` (**Gate A `PASS`**, nearest JPL `199.3''`).
  * **`MBA0011` (`HDU 7 / sci_0000`):** `71f S/N = 17.07` (`clip = 16.63`, `VR = 25.72`, `24.88'' hr⁻¹`, `0.20''` RMS, `5/5` sub-stacks); `50` unseen frames, `z_raw = 6.81`, **`z_cal = 6.30`**, `min_z_lobo_cal = 3.44` (**Gate A `PASS`**, nearest JPL `146.7''`).
* **`56`-frame Gate A/B verification & ADES PSV export (`HDU 4–6, 8–10`):** Fetching all `71` `2022-05-26/27` exposures plus `3` dark `2022-05-25` template frames for `HDU 4, 5, 6, 8, 9, 10` and running `56`-frame Gate A/B (`478–494` blank tracks per CCD, `sigma_emp = 1.013–1.228`; [hdu4_10_mba_gate_ab.csv](data/hdu4_10_mba_gate_ab.csv)) promoted **`10/23` additional Gate A `PASS` sub-km MBAs** (`MBA0012`–`MBA0021`), bringing the total `71`-frame Gate A-verified, JPL-cleared (`V <= 28`) MBA tally across `9` clean DECam CCDs to **`21`**. All `10` are packaged in **`5`-epoch (`14`-frame sub-stack) `0.20"` RMS** ADES PSV ([MBA_HDU4_10_W84.psv](data/MBA_HDU4_10_W84.psv), [mba_hdu4_10_cleared_catalog.csv](data/mba_hdu4_10_cleared_catalog.csv)):
  * **`MBA0012` (`HDU 4 / S25 / sci_0001`):** `71f S/N = 14.14` (`VR = 26.00`, `26.21'' hr⁻¹`, `0.20''` RMS, `5/5` sub-stacks); `53` unseen frames, **`z_cal = 8.60`**, `min_z_lobo_cal = 6.70` (**Gate A `PASS`**, nearest JPL `108.0''`).
  * **`MBA0013` (`HDU 5 / S26 / sci_0000`):** `71f S/N = 17.43` (`VR = 25.76`, `24.07'' hr⁻¹`, `0.20''` RMS, `5/5` sub-stacks); `53` unseen frames, **`z_cal = 11.98`**, `min_z_lobo_cal = 10.06` (**Gate A `PASS`**, nearest JPL `260.9''`).
  * **`MBA0014` (`HDU 5 / S26 / sci_0006`):** `71f S/N = 12.83` (`VR = 26.08`, `23.54'' hr⁻¹`, `0.20''` RMS, `5/5` sub-stacks); `50` unseen frames, **`z_cal = 7.16`**, `min_z_lobo_cal = 5.23` (**Gate A `PASS`**, nearest JPL `185.2''`).
  * **`MBA0015` (`HDU 6 / S27 / sci_0001`):** `71f S/N = 17.20` (`VR = 25.65`, `23.52'' hr⁻¹`, `0.20''` RMS, `5/5` sub-stacks); `46` unseen frames, **`z_cal = 10.84`**, `min_z_lobo_cal = 8.75` (**Gate A `PASS`**, nearest JPL `136.5''`).
  * **`MBA0016` (`HDU 6 / S27 / sci_0005`):** `71f S/N = 14.27` (`VR = 25.99`, `23.03'' hr⁻¹`, `0.20''` RMS, `5/5` sub-stacks); `46` unseen frames, **`z_cal = 5.39`**, `min_z_lobo_cal = 3.34` (**Gate A `PASS`**, nearest JPL `44.4''`).
  * **`MBA0017` (`HDU 8 / S20 / sci_0000`):** `71f S/N = 17.17` (`VR = 25.69`, `23.35'' hr⁻¹`, `0.20''` RMS, `5/5` sub-stacks); `48` unseen frames, **`z_cal = 7.78`**, `min_z_lobo_cal = 5.79` (**Gate A `PASS`**, nearest JPL `85.6''`).
  * **`MBA0018` (`HDU 8 / S20 / sci_0003`):** `71f S/N = 14.14` (`VR = 25.96`, `24.83'' hr⁻¹`, `0.20''` RMS, `5/5` sub-stacks); `56` unseen frames, **`z_cal = 5.30`**, `min_z_lobo_cal = 3.71` (**Gate A `PASS`**, nearest JPL `154.0''`).
  * **`MBA0019` (`HDU 9 / S21 / sci_0000`):** `71f S/N = 19.43` (`VR = 25.55`, `23.23'' hr⁻¹`, `0.20''` RMS, `5/5` sub-stacks); `45` unseen frames, **`z_cal = 8.19`**, `min_z_lobo_cal = 5.96` (**Gate A `PASS`**, nearest JPL `85.3''`).
  * **`MBA0020` (`HDU 10 / S22 / sci_0000`):** `71f S/N = 20.20` (`VR = 25.38`, `27.31'' hr⁻¹`, `0.20''` RMS, `5/5` sub-stacks); `38` unseen frames, **`z_cal = 8.57`**, `min_z_lobo_cal = 6.50` (**Gate A `PASS`**, nearest JPL `230.9''`).
  * **`MBA0021` (`HDU 10 / S22 / sci_0003`):** `71f S/N = 14.16` (`VR = 25.92`, `23.58'' hr⁻¹`, `0.20''` RMS, `5/5` sub-stacks); `52` unseen frames, **`z_cal = 8.95`**, `min_z_lobo_cal = 6.66` (**Gate A `PASS`**, nearest JPL `123.6''`).
* **Cross-CCD `5.20 hr` arc extension (`2022-05-26_north`, `HDU 60 / N29`, `56` unseen dark frames `02:21–04:38 UTC`):** Propagating the `2.89 hr` `S27` linear tracks of `MBA0015` and `MBA0016` onto the adjacent `2022-05-26_north` pointing (`215.55°, -11.66°`) blindly recovered both objects on **`HDU 60 / N29`** (`data/linking_20220526_north_hdu60_manifest.csv`), extending each arc from `2.89 hr` (`71` frames) to **`5.20 hr` (`120` valid frames across 2 independent CCDs `S27` + `N29`)**:
  * **`MBA0015` (`S27 → N29`):** Nominal track `z_raw = 17.69`, **`z_cal = 17.91`** (`N = 470` blank tracks, `sigma_emp = 0.987`); peak within **`0.52''`** at `z_raw = 19.06`, **`z_cal = 19.30`**, `min_z_lobo_cal = 16.90` (**Gate A `PASS`**). `10`-epoch (`4.71 hr` midpoint span) `N29` sub-stack S/Ns `[10.9, 8.9, 9.4, 8.2, 9.6]`, linear RMS `(0.080'', 0.072'')`, quadratic RMS `(0.080'', 0.072'')`, acceleration `(+0.0085, -0.0007)''/hr²`.
  * **`MBA0016` (`S27 → N29`):** Nominal track `z_raw = 9.98`, **`z_cal = 10.62`** (`N = 472` blank tracks, `sigma_emp = 0.940`); peak within **`0.52''`** at `z_raw = 10.90`, **`z_cal = 11.60`**, `min_z_lobo_cal = 7.97` (**Gate A `PASS`**). `10`-epoch (`4.71 hr` midpoint span) `N29` sub-stack S/Ns `[2.3, 5.2, 2.5, 7.6, 8.9]`, linear RMS `(0.152'', 0.078'')`, quadratic RMS `(0.131'', 0.065'')`, acceleration `(-0.0764, +0.0437)''/hr²`.
  * **`10`-Epoch ADES PSV Export:** Packaged as `20` rows (`2` objects × `10` epochs) in [`data/MBA0015_MBA0016_5hr_W84.psv`](../data/MBA0015_MBA0016_5hr_W84.psv) and dry-run validated on MPC `/submit_psv_test` (`2026-12-13T02:20:11.680_000012td`, `Final Status: valid`, zero warnings/errors; live `/submit_psv` held pending SARC `W84` guidance).

### Run A4: 14-CCD Focal-Plane Scaling (`HDU 11–14`: `S23, S24, S14, S15`)

Expanded the `20`-frame KBO (`1.5–4.5'' hr⁻¹`) and `15`-frame MBA (`24–46'' hr⁻¹`) searches across `4` additional DECam CCDs (`HDU 11–14`: `S23, S24, S14, S15`, bringing the `2022-05-26` searched footprint to `14` CCDs / `~0.39 deg²`):

* **KBO search (`HDU 11–14`):** Recovered `3/4` injected synthetic KBOs per CCD (`VR = 25.93–26.24`), yielding `0` science peaks on `S23` and `S24` (vs. `2` null each), `2` on `S14` (`data/kbo_candidates_hdu13.csv`), and `1` on `S15` (`data/kbo_candidates_hdu14.csv`, `data/multiccd_kbo_hdu13_14_candidates.csv`). On `51` unseen held-out frames, both `S14 / sci_0000` (`z_cal = 0.55`) and `S15 / sci_0000` (`z_cal = 0.02`) failed Gate A (`data/hdu13_gate_ab.csv`, `data/hdu14_gate_ab.csv`).
* **MBA search (`HDU 11–14`) & `71`-frame Gate A/B (`HDU 11–14`):** Yielded **`20` unique spatial MBA candidates vs. `0` null-control peaks** (`11` on `HDU 11–12` in `data/multiccd_mba_hdu11_12_candidates.csv`; `9` on `HDU 13–14` in `data/multiccd_mba_hdu13_14_candidates.csv`). Full `71`-frame Gate A/B verification across all `4` CCDs (`data/hdu11_gate_ab.csv`, `data/hdu12_gate_ab.csv`, `data/hdu13_gate_ab.csv`, `data/hdu14_gate_ab.csv`; `sigma_emp = 0.928–1.117`) confirmed **`8` new Gate A `PASS`, JPL-cleared (`V <= 28`) sub-km MBAs (`MBA0022`–`MBA0029`)**, packaged as `40` rows (`8` × `5` epochs) in [`data/MBA_HDU11_14_W84.psv`](../data/MBA_HDU11_14_W84.psv) (`data/mba_hdu11_14_summary.csv`), dry-run validated on MPC `/submit_psv_test` (`2026-12-14T15:04:55.502_000013KW`, `Final Status: valid`, zero warnings/errors), submitted live to MPC `/submit_psv` (**`2026-12-14T18:50:28.738_0000CPQt`**; pending SARC `W84` review), and opened on Skydex ([PR #1536](https://github.com/macrogrants/skydex/pull/1536); bringing the verified MBA tally across `13` clean CCDs to `29`):
  * **`MBA0022` (`HDU 11 / S23 / sci_0000`):** `71f S/N = 15.24` (`VR = 25.98`, `23.57'' hr⁻¹`, `RMS = (0.047'', 0.102'')`, `5/5` epochs); `35` unseen frames, **`z_cal = 8.44`**, `min_z_lobo_cal = 5.86` (**Gate A `PASS`**, nearest JPL `87.33''`).
  * **`MBA0023` (`HDU 11 / S23 / sci_0001`):** `71f S/N = 11.95` (`VR = 25.76`, `23.51'' hr⁻¹`, `RMS = (0.236'', 0.225'')`, `5/5` epochs); `29` unseen frames, **`z_cal = 6.18`**, `min_z_lobo_cal = 3.60` (**Gate A `PASS`**, nearest JPL `217.2''`).
  * **`MBA0024` (`HDU 12 / S24 / sci_0000`):** `71f S/N = 19.47` (`VR = 25.43`, `23.58'' hr⁻¹`, `RMS = (0.078'', 0.047'')`, `5/5` epochs); `30` unseen frames, **`z_cal = 8.58`**, `min_z_lobo_cal = 6.13` (**Gate A `PASS`**, nearest JPL `115.0''`).
  * **`MBA0025` (`HDU 12 / S24 / sci_0003`):** `71f S/N = 18.21` (`VR = 25.61`, `25.71'' hr⁻¹`, `RMS = (0.087'', 0.051'')`, `5/5` epochs); `31` unseen frames, **`z_cal = 7.74`**, `min_z_lobo_cal = 5.39` (**Gate A `PASS`**, nearest JPL `165.2''`).
  * **`MBA0026` (`HDU 12 / S24 / sci_0012`):** `71f S/N = 16.97` (`VR = 25.81`, `24.43'' hr⁻¹`, `RMS = (0.045'', 0.073'')`, `5/5` epochs); `36` unseen frames, **`z_cal = 11.69`**, `min_z_lobo_cal = 8.85` (**Gate A `PASS`**, nearest JPL `108.2''`).
  * **`MBA0027` (`HDU 13 / S14 / sci_0000`):** `71f S/N = 18.90` (`VR = 25.52`, `26.29'' hr⁻¹`, `RMS = (0.319'', 0.136'')`, `5/5` epochs); `26` unseen frames, **`z_cal = 9.13`**, `min_z_lobo_cal = 6.88` (**Gate A `PASS`**, nearest JPL `149.4''`).
  * **`MBA0028` (`HDU 13 / S14 / sci_0013`):** `71f S/N = 12.20` (`VR = 26.08`, `23.93'' hr⁻¹`, `RMS = (0.137'', 0.029'')`, `5/5` epochs); `32` unseen frames, **`z_cal = 6.96`**, `min_z_lobo_cal = 5.41` (**Gate A `PASS`**, nearest JPL `174.8''`).
  * **`MBA0029` (`HDU 14 / S15 / sci_0000`):** `71f S/N = 14.89` (`VR = 26.05`, `23.78'' hr⁻¹`, `RMS = (0.142'', 0.396'')`, `5/5` epochs); `22` unseen frames, **`z_cal = 8.18`**, `min_z_lobo_cal = 5.05` (**Gate A `PASS`**, nearest JPL `65.29''`).

### 4.2 `18`-CCD Scaling (`HDU 15–18`: `S16, S17, S18, S19`, `~0.50 deg²` cumulative)

Expanded the `20`-frame KBO and `15`-frame MBA searches across `4` more DECam CCDs (`HDU 15–18`; `src/run_multiccd_kbo.py` + `src/pipeline.py` `mode="mba"`, `scripts/verify_hdu15_18_gate_ab.py`):

* **KBO & MBA Discovery Search (`HDU 15–18`):** `20` science peaks vs. `2` null-control peaks in the `20`-frame KBO cone (`7` spatially unique KBO candidates; `data/multiccd_kbo_hdu15_18_candidates.csv`), and **`57` science peaks vs. `0` null-control peaks** in the `15`-frame MBA cone (`13` spatially unique MBA candidates; `data/multiccd_mba_hdu15_18_candidates.csv`).
* **`69`-Frame Gate A/B, Packaging & Skydex (`HDU 15–18`):** Full `69`-frame discovery-disjoint verification across all `4` CCDs (`data/hdu15_gate_ab.csv`–`data/hdu18_gate_ab.csv`; `sigma_emp = 0.764–0.905`), `5`-epoch ADES PSV packaging (`scripts/package_hdu15_18.py`, `data/hdu15_18_packaged_summary.csv`, `figures/hdu15_18_cutouts/*.webp`), and JPL `sb_ident.api` (`V <= 28`) clearance (`data/hdu15_18_gate_a_pass.csv`) confirmed **`1` new Gate A `PASS` KBO (`KBO0005`)** (`data/KBO0005_W84.psv`, MPC `/submit_psv_test` `2026-12-15T00:28:24.548_000013ji`, live MPC `/submit_psv` **`2026-12-15T02:30:30.138_0000CPmh`**) and **`5` new Gate A `PASS` sub-km MBAs (`MBA0030`–`MBA0034`)** (`data/MBA_HDU16_18_W84.psv`, MPC `/submit_psv_test` `2026-12-15T00:28:25.085_000013jj`, live MPC `/submit_psv` **`2026-12-15T02:30:31.213_0000CPmi`**; pending SARC `W84` review; Skydex [PR #1640](https://github.com/macrogrants/skydex/pull/1640); bringing the verified tally across `17` clean CCDs to **`4` KBOs** and **`34` MBAs**):
  * **`KBO0005` (`S16 / KBO sci_0000`):** `69f S/N = 10.72`, `rate = 3.00''/hr`, `RMS = (0.036'', 0.034'')`, `n_ho = 45`, `z_cal = 9.82`, `min_z_lobo_cal = 7.76`, nearest JPL `(2020 UD17)` at `181.08''` (`0` matches; `S19 / KBO sci_0000` reached `z_cal = 4.85`, `min_z_lobo_cal = 3.74`, below the `5.0` gate)
  * **`MBA0030` (`S17 / MBA sci_0000`):** `69f S/N = 11.03`, `rate = 26.07''/hr`, `RMS = (0.172'', 0.151'')`, `n_ho = 31`, `z_cal = 7.37`, `min_z_lobo_cal = 5.36`, nearest JPL `81772 (2000 JN68)` at `151.20''`
  * **`MBA0031` (`S17 / MBA sci_0012`):** `69f S/N = 8.00`, `rate = 24.10''/hr`, `RMS = (0.143'', 0.091'')`, `n_ho = 47`, `z_cal = 5.51`, `min_z_lobo_cal = 3.58`, nearest JPL `353969 (1999 XG244)` at `75.43''`
  * **`MBA0032` (`S17 / MBA sci_0013`):** `69f S/N = 9.53`, `rate = 27.88''/hr`, `RMS = (0.060'', 0.153'')`, `n_ho = 52`, `z_cal = 8.13`, `min_z_lobo_cal = 6.47`, nearest JPL `353969 (1999 XG244)` at `98.83''`
  * **`MBA0033` (`S18 / MBA sci_0004`):** `69f S/N = 10.57`, `rate = 24.10''/hr`, `RMS = (0.043'', 0.067'')`, `n_ho = 50`, `z_cal = 10.94`, `min_z_lobo_cal = 8.60`, nearest JPL `389877 (2012 SX25)` at `200.35''`
  * **`MBA0034` (`S19 / MBA sci_0000`):** `69f S/N = 12.22`, `rate = 23.86''/hr`, `RMS = (0.060'', 0.079'')`, `n_ho = 39`, `z_cal = 11.25`, `min_z_lobo_cal = 8.40`, nearest JPL `(2011 GY107)` at `148.68''`

### 4.3 `22`-CCD Scaling (`HDU 19–22`: `S8, S9, S10, S11`, `~0.61 deg²` cumulative)

Expanded the `20`-frame KBO and `15`-frame MBA searches across `4` more DECam CCDs (`HDU 19–22`; `src/run_multiccd_kbo.py` + `src/pipeline.py` `mode="mba"`, `scripts/verify_hdu_batch_gate_ab.py`):

* **KBO & MBA Discovery Search (`HDU 19–22`):** `10` science peaks vs. `2` null-control peaks in the `20`-frame KBO cone (`3` spatially unique KBO candidates; `data/multiccd_kbo_hdu19_22_candidates.csv`), and **`75` science peaks vs. `0` null-control peaks** in the `15`-frame MBA cone (`23` spatially unique MBA candidates; `data/multiccd_mba_hdu19_22_candidates.csv`).
* **`69`-Frame Gate A/B, Packaging & Skydex (`HDU 19–22`):** Full `69`-frame discovery-disjoint verification across all `4` CCDs (`data/hdu19_gate_ab.csv`–`data/hdu22_gate_ab.csv`), `5`-epoch ADES PSV packaging (`scripts/package_hdu19_22.py`, `data/hdu19_22_packaged_summary.csv`, `figures/hdu19_22_cutouts/*.webp`), and JPL `sb_ident.api` (`V <= 28`) clearance (`data/hdu19_22_gate_a_pass.csv`) confirmed **`1` new Gate A `PASS` KBO (`KBO0006`)** (`data/KBO0006_W84.psv`, MPC `/submit_psv_test` `2026-12-15T14:22:39.167_000013sj`, live MPC `/submit_psv` **`2026-12-16T14:38:35.699_0000CQ6U`**) and **`8` new Gate A `PASS` sub-km MBAs (`MBA0035`–`MBA0042`)** (`data/MBA_HDU19_22_W84.psv`, MPC `/submit_psv_test` `2026-12-15T14:22:39.941_000013sk`, live MPC `/submit_psv` **`2026-12-16T14:38:37.014_0000CQ6V`**; pending SARC `W84` review; Skydex [PR #1726](https://github.com/macrogrants/skydex/pull/1726); bringing the verified tally across `21` clean CCDs to **`5` KBOs** and **`42` MBAs**):
  * **`KBO0006` (`S10 / KBO sci_0004`):** `69f S/N = 9.72`, `rate = 2.73''/hr`, `RMS = (0.070'', 0.091'')`, `z_cal = 6.86`, `min_z_lobo_cal = 4.50`, nearest JPL `(2019 SH270)` at `414.38''` (`0` matches)
  * **`MBA0035` (`S8 / MBA sci_0000`):** `69f S/N = 12.61`, `rate = 23.89''/hr`, `RMS = (0.025'', 0.055'')`, `z_cal = 12.84`, `min_z_lobo_cal = 10.33`, nearest JPL `274412 (2008 RH145)` at `139.44''`
  * **`MBA0036` (`S9 / MBA sci_0000`):** `69f S/N = 11.69`, `rate = 25.98''/hr`, `RMS = (0.049'', 0.062'')`, `z_cal = 8.64`, `min_z_lobo_cal = 5.69`, nearest JPL `466463 (2013 TG122)` at `182.05''`
  * **`MBA0037` (`S9 / MBA sci_0009`):** `69f S/N = 10.06`, `rate = 23.88''/hr`, `RMS = (0.149'', 0.039'')`, `z_cal = 8.98`, `min_z_lobo_cal = 6.56`, nearest JPL `656216 (2015 XM281)` at `57.67''`
  * **`MBA0038` (`S10 / MBA sci_0000`):** `69f S/N = 10.42`, `rate = 23.80''/hr`, `RMS = (0.055'', 0.042'')`, `z_cal = 8.73`, `min_z_lobo_cal = 5.78`, nearest JPL `373818 (2002 WV26)` at `297.66''`
  * **`MBA0039` (`S10 / MBA sci_0004`):** `69f S/N = 7.11`, `rate = 23.78''/hr`, `RMS = (0.111'', 0.078'')`, `z_cal = 5.54`, `min_z_lobo_cal = 4.08`, nearest JPL `373818 (2002 WV26)` at `290.54''`
  * **`MBA0040` (`S11 / MBA sci_0000`):** `69f S/N = 9.37`, `rate = 23.81''/hr`, `RMS = (0.033'', 0.075'')`, `z_cal = 7.80`, `min_z_lobo_cal = 6.14`, nearest JPL `(2022 KJ45)` at `105.51''`
  * **`MBA0041` (`S11 / MBA sci_0001`):** `69f S/N = 11.05`, `rate = 28.11''/hr`, `RMS = (0.041'', 0.074'')`, `z_cal = 10.22`, `min_z_lobo_cal = 8.55`, nearest JPL `252484 (2001 UV73)` at `32.57''`
  * **`MBA0042` (`S11 / MBA sci_0007`):** `69f S/N = 8.23`, `rate = 25.78''/hr`, `RMS = (0.059'', 0.040'')`, `z_cal = 5.42`, `min_z_lobo_cal = 3.78`, nearest JPL `181312 (2006 QV39)` at `141.39''`

### 4.4 `26`-CCD Scaling (`HDU 23–26`: `S12, S13, S1, S2`, `~0.72 deg²` cumulative)

Expanded the `20`-frame KBO and `15`-frame MBA searches across `4` more DECam CCDs (`HDU 23–26`; `src/run_multiccd_kbo.py` + `src/pipeline.py` `mode="mba"`, `scripts/verify_hdu_batch_gate_ab.py`):

* **KBO & MBA Discovery Search (`HDU 23–26`):** `20` science peaks vs. `3` null-control peaks in the `20`-frame KBO cone (`data/multiccd_kbo_hdu23_26_candidates.csv`), and **`42` science peaks vs. `0` null-control peaks** in the `15`-frame MBA cone (`data/multiccd_mba_hdu23_26_candidates.csv`).
* **`69`-Frame Gate A/B & JPL Clearance (`HDU 23–26`):** Full `69`-frame discovery-disjoint verification across all `4` CCDs (`data/hdu23_gate_ab.csv`–`data/hdu26_gate_ab.csv`) and JPL `sb_ident.api` (`V <= 28`) clearance (`data/hdu23_26_gate_a_pass.csv`) confirmed **`2` new Gate A `PASS` KBOs** and **`3` new Gate A `PASS` sub-km MBAs** (bringing the verified tally across `25` clean CCDs to **`7` KBOs** and **`45` MBAs**):
  * `S12 / KBO sci_0000`: `rate = 2.20''/hr`, `z_cal = 7.47`, `min_z_lobo_cal = 5.72`, nearest JPL `233048 (2005 GK49)` at `661.57''` (`0` matches)
  * `S1 / KBO sci_0000`: `rate = 2.91''/hr`, `z_cal = 7.85`, `min_z_lobo_cal = 5.54`, nearest JPL `49270 (1998 UB9)` at `291.36''` (`0` matches)
  * `S13 / MBA sci_0000`: `rate = 24.04''/hr`, `z_cal = 6.08`, `min_z_lobo_cal = 4.29`, nearest JPL `(2018 TM81)` at `1012.21''`
  * `S1 / MBA sci_0004`: `rate = 24.07''/hr`, `z_cal = 7.30`, `min_z_lobo_cal = 5.37`, nearest JPL `40793 (1999 TZ33)` at `180.46''`
  * `S2 / MBA sci_0000`: `rate = 28.04''/hr`, `z_cal = 9.15`, `min_z_lobo_cal = 7.33`, nearest JPL `(2021 AY8)` at `109.38''`

### 4.5 `30`-CCD Scaling (`HDU 27–30`: `S3, S4, S5, S6`, `~0.83 deg²` cumulative)

Expanded the `20`-frame KBO and `15`-frame MBA searches across `4` more DECam CCDs (`HDU 27–30`; `src/run_multiccd_kbo.py` + `src/pipeline.py` `mode="mba"`, `scripts/verify_hdu_batch_gate_ab.py`):

* **KBO & MBA Discovery Search (`HDU 27–30`):** `35` science peaks vs. `21` null-control peaks in the `20`-frame KBO cone (`data/multiccd_kbo_hdu27_30_candidates.csv`), and `75` science peaks vs. `18` null-control peaks in the `15`-frame MBA cone (`17` of `18` null peaks on `HDU 30 / S6`; `data/multiccd_mba_hdu27_30_candidates.csv`).
* **`69`-Frame Gate A/B, Packaging & Skydex (`HDU 23–30`):** Full `69`-frame discovery-disjoint verification across `HDU 23–30` (`data/hdu23_gate_ab.csv`–`data/hdu30_gate_ab.csv`), `5`-epoch ADES PSV packaging (`scripts/package_hdu23_30.py`, `data/hdu23_30_packaged_summary.csv`, `figures/hdu23_30_cutouts/*.webp`), and JPL `sb_ident.api` (`V <= 28`) clearance (`data/hdu23_26_gate_a_pass.csv`, `data/hdu27_30_gate_a_pass.csv`) rejected the `S6` artifact peaks and confirmed **`3` new Gate A `PASS` KBOs (`KBO0007`–`KBO0009`)** (`data/KBO0007_0009_W84.psv`, MPC `/submit_psv_test` `2026-12-16T14:31:07.844_0000147a`, live MPC `/submit_psv` **`2026-12-16T14:38:38.257_0000CQ6W`**) and **`9` new Gate A `PASS` sub-km MBAs (`MBA0043`–`MBA0051`)** (`data/MBA_HDU24_30_W84.psv`, MPC `/submit_psv_test` `2026-12-16T14:31:14.325_0000147b`, live MPC `/submit_psv` **`2026-12-16T14:38:39.293_0000CQ6X`**; pending SARC `W84` review; Skydex [PR #1914](https://github.com/macrogrants/skydex/pull/1914); bringing the verified tally across `29` clean CCDs to **`8` KBOs** and **`51` MBAs**):
  * **`KBO0007` (`S12 / KBO sci_0000`):** `69f S/N = 12.90`, `rate = 2.32''/hr`, `RMS = (0.039'', 0.042'')`, `z_cal = 7.47`, `min_z_lobo_cal = 5.72`, nearest JPL `233048 (2005 GK49)` at `661.57''`
  * **`KBO0008` (`S1 / KBO sci_0000`):** `69f S/N = 12.36`, `rate = 2.74''/hr`, `RMS = (0.102'', 0.041'')`, `z_cal = 7.85`, `min_z_lobo_cal = 5.54`, nearest JPL `49270 (1998 UB9)` at `291.36''`
  * **`KBO0009` (`S3 / KBO sci_0000`):** `69f S/N = 8.41`, `rate = 2.28''/hr`, `RMS = (0.100'', 0.082'')`, `z_cal = 6.02`, `min_z_lobo_cal = 3.95`, nearest JPL `(2022 KM14)` at `164.78''`
  * **`MBA0043` (`S13 / MBA sci_0000`):** `69f S/N = 9.10`, `rate = 23.88''/hr`, `RMS = (0.116'', 0.060'')`, `z_cal = 6.08`, `min_z_lobo_cal = 4.29`, nearest JPL `(2018 TM81)` at `1012.21''`
  * **`MBA0044` (`S1 / MBA sci_0004`):** `69f S/N = 8.59`, `rate = 23.90''/hr`, `RMS = (0.101'', 0.053'')`, `z_cal = 7.30`, `min_z_lobo_cal = 5.37`, nearest JPL `40793 (1999 TZ33)` at `180.46''`
  * **`MBA0045` (`S2 / MBA sci_0000`):** `69f S/N = 10.32`, `rate = 27.94''/hr`, `RMS = (0.126'', 0.038'')`, `z_cal = 9.15`, `min_z_lobo_cal = 7.33`, nearest JPL `(2021 AY8)` at `109.38''`
  * **`MBA0046` (`S3 / MBA sci_0000`):** `69f S/N = 11.14`, `rate = 28.09''/hr`, `RMS = (0.064'', 0.077'')`, `z_cal = 11.30`, `min_z_lobo_cal = 9.18`, nearest JPL `(2019 UP146)` at `163.63''`
  * **`MBA0047` (`S3 / MBA sci_0014`):** `69f S/N = 7.21`, `rate = 24.11''/hr`, `RMS = (0.060'', 0.093'')`, `z_cal = 6.82`, `min_z_lobo_cal = 4.28`, nearest JPL `(2019 UP146)` at `32.32''`
  * **`MBA0048` (`S5 / MBA sci_0001`):** `69f S/N = 9.28`, `rate = 23.80''/hr`, `RMS = (0.127'', 0.017'')`, `z_cal = 8.33`, `min_z_lobo_cal = 6.60`, nearest JPL `(2019 WD21)` at `250.62''`
  * **`MBA0049` (`S5 / MBA sci_0003`):** `69f S/N = 7.31`, `rate = 23.81''/hr`, `RMS = (0.031'', 0.027'')`, `z_cal = 5.59`, `min_z_lobo_cal = 4.29`, nearest JPL `(2019 SP246)` at `99.20''`
  * **`MBA0050` (`S6 / MBA sci_0001`):** `69f S/N = 10.46`, `rate = 23.86''/hr`, `RMS = (0.081'', 0.068'')`, `z_cal = 7.49`, `min_z_lobo_cal = 5.31`, nearest JPL `(2025 AS7)` at `129.48''`
  * **`MBA0051` (`S6 / MBA sci_0007`):** `69f S/N = 8.74`, `rate = 30.06''/hr`, `RMS = (0.106'', 0.093'')`, `z_cal = 6.38`, `min_z_lobo_cal = 4.17`, nearest JPL `627472 (2008 VM85)` at `296.40''`

### 4.6 `34`-CCD Scaling (`HDU 31–34`: `S7, N1, N2, N3`, `~0.94 deg²` cumulative)

Expanded the `20`-frame KBO and `15`-frame MBA searches across `4` more DECam CCDs (`HDU 31–34`; `src/run_multiccd_kbo.py` + `src/pipeline.py` `mode="mba"`, `scripts/verify_hdu_batch_gate_ab.py`):

* **KBO & MBA Discovery Search (`HDU 31–34`):** `HDU 31 (S7)` (`75` KBO science vs. `110` null; `333` MBA science vs. `1284` null) and `HDU 34 (N3)` (`sky_mad = 24.53–28.50`, `137` KBO science vs. `141` null; `282` MBA science vs. `204` null) showed severe artifact/amplifier contamination and were excluded (as with `HDU 3 / S31`). On clean `HDU 32 (N1)` and `HDU 33 (N2)`, the search yielded `14` KBO science peaks vs. `1` null (`data/multiccd_kbo_hdu31_34_candidates.csv`) and `21` MBA science peaks vs. `0` null-control peaks (`data/multiccd_mba_hdu31_34_candidates.csv`).
* **`69`-Frame Gate A/B & JPL Clearance (`HDU 32–33`):** Full `69`-frame discovery-disjoint verification on `HDU 32–33` (`data/hdu32_gate_ab.csv`, `data/hdu33_gate_ab.csv`; `sigma_emp = 0.781–0.880`) and JPL `sb_ident.api` (`V <= 28`) clearance (`data/hdu31_34_gate_a_pass.csv`) confirmed **`1` new Gate A `PASS` KBO (`KBO0010`)** and **`2` new Gate A `PASS` sub-km MBAs (`MBA0052`–`MBA0053`)** (bringing the verified tally across `31` clean CCDs to **`9` KBOs** and **`53` MBAs**):
  * **`KBO0010` (`N1 / KBO sci_0003`):** `rate = 2.91''/hr`, `z_cal = 8.55`, `min_z_lobo_cal = 5.84`, nearest JPL `616721 (1998 SP178)` at `286.49''`
  * **`MBA0052` (`N1 / MBA sci_0000`):** `rate = 24.07''/hr`, `z_cal = 7.44`, `min_z_lobo_cal = 5.68`, nearest JPL `259621 (2003 WY)` at `318.46''`
  * **`MBA0053` (`N2 / MBA sci_0000`):** `rate = 24.03''/hr`, `z_cal = 11.63`, `min_z_lobo_cal = 9.64`, nearest JPL `78772 (2002 VA44)` at `160.04''`

### 4.7 `38`-CCD Scaling (`HDU 35–38`: `N4, N5, N6, N7`, `~1.05 deg²` cumulative)

Expanded the `20`-frame KBO and `15`-frame MBA searches across `4` more DECam CCDs (`HDU 35–38`; `src/run_multiccd_kbo.py` + `src/pipeline.py` `mode="mba"`, `scripts/verify_hdu_batch_gate_ab.py`):

* **KBO & MBA Discovery Search (`HDU 35–38`):** `HDU 35 (N4)` (`sky_mad = 19.54–20.50`, `57` KBO science vs. `76` null; `59` MBA science vs. `16` null) showed artifact/noise contamination and was excluded. On clean `HDU 36–38` (`N5, N6, N7`), the search yielded `13` KBO science peaks vs. `8` null (`data/multiccd_kbo_hdu35_38_candidates.csv`) and `59` MBA science peaks vs. `0` null-control peaks (`data/multiccd_mba_hdu35_38_candidates.csv`).
* **`69`-Frame Gate A/B, Packaging & Skydex (`HDU 31–38`):** Full `69`-frame discovery-disjoint verification on `HDU 36–38` (`data/hdu36_gate_ab.csv`–`data/hdu38_gate_ab.csv`; `sigma_emp = 0.795–0.956`), `5`-epoch ADES PSV packaging (`scripts/package_hdu31_38.py`, `data/hdu31_38_packaged_summary.csv`, `figures/hdu31_38_cutouts/*.webp`), and JPL `sb_ident.api` (`V <= 28`) clearance (`data/hdu31_34_gate_a_pass.csv`, `data/hdu35_38_gate_a_pass.csv`) confirmed **`2` new Gate A `PASS` KBOs (`KBO0010`–`KBO0011`)** (`data/KBO0010_0011_W84.psv`) and **`9` new Gate A `PASS` sub-km MBAs (`MBA0052`–`MBA0060`)** (`data/MBA_HDU32_38_W84.psv`; pre-checked with `scripts/check_sarc_readiness.py` and published to Skydex [PR #2028](https://github.com/macrogrants/skydex/pull/2028) ahead of MPC submission per the 11 Dec 2026 archival policy; bringing the verified tally across `34` clean CCDs to **`10` KBOs** and **`60` MBAs**):
  * **`KBO0010` (`N1 / KBO sci_0003`):** `69f S/N = 12.92`, `rate = 2.74''/hr`, `RMS = (0.048'', 0.055'')`, `z_cal = 8.55`, `min_z_lobo_cal = 5.84`, nearest JPL `616721 (1998 SP178)` at `286.49''`
  * **`KBO0011` (`N6 / KBO sci_0000`):** `69f S/N = 10.39`, `rate = 2.74''/hr`, `RMS = (0.020'', 0.095'')`, `z_cal = 6.30`, `min_z_lobo_cal = 4.16`, nearest JPL `101525 (1998 XM65)` at `83.03''`
  * **`MBA0052` (`N1 / MBA sci_0000`):** `69f S/N = 9.03`, `rate = 24.23''/hr`, `RMS = (0.064'', 0.178'')`, `z_cal = 7.44`, `min_z_lobo_cal = 5.68`, nearest JPL `259621 (2003 WY)` at `318.46''`
  * **`MBA0053` (`N2 / MBA sci_0000`):** `69f S/N = 11.71`, `rate = 24.18''/hr`, `RMS = (0.076'', 0.078'')`, `z_cal = 11.63`, `min_z_lobo_cal = 9.64`, nearest JPL `78772 (2002 VA44)` at `160.04''`
  * **`MBA0054` (`N5 / MBA sci_0000`):** `69f S/N = 10.50`, `rate = 24.00''/hr`, `RMS = (0.069'', 0.077'')`, `z_cal = 8.63`, `min_z_lobo_cal = 6.44`, nearest JPL `822929 (2015 XQ170)` at `106.63''`
  * **`MBA0055` (`N5 / MBA sci_0011`):** `69f S/N = 10.52`, `rate = 24.08''/hr`, `RMS = (0.129'', 0.122'')`, `z_cal = 8.07`, `min_z_lobo_cal = 5.62`, nearest JPL `(2022 JW9)` at `38.22''`
  * **`MBA0056` (`N6 / MBA sci_0000`):** `69f S/N = 8.21`, `rate = 27.91''/hr`, `RMS = (0.115'', 0.125'')`, `z_cal = 5.28`, `min_z_lobo_cal = 4.13`, nearest JPL `215317 (2001 TV58)` at `129.96''`
  * **`MBA0057` (`N6 / MBA sci_0009`):** `69f S/N = 7.49`, `rate = 26.10''/hr`, `RMS = (0.078'', 0.057'')`, `z_cal = 5.77`, `min_z_lobo_cal = 4.14`, nearest JPL `101525 (1998 XM65)` at `30.96''`
  * **`MBA0058` (`N7 / MBA sci_0000`):** `69f S/N = 9.67`, `rate = 23.92''/hr`, `RMS = (0.123'', 0.034'')`, `z_cal = 6.10`, `min_z_lobo_cal = 4.18`, nearest JPL `(2022 KS28)` at `97.56''`
  * **`MBA0059` (`N7 / MBA sci_0006`):** `69f S/N = 13.18`, `rate = 23.99''/hr`, `RMS = (0.115'', 0.058'')`, `z_cal = 10.88`, `min_z_lobo_cal = 7.98`, nearest JPL `(2022 KS28)` at `90.21''`
  * **`MBA0060` (`N7 / MBA sci_0018`):** `69f S/N = 9.82`, `rate = 23.89''/hr`, `RMS = (0.190'', 0.102'')`, `z_cal = 8.41`, `min_z_lobo_cal = 6.09`, nearest JPL `(2013 GM170)` at `298.36''`

### 4.8 Full `61`-CCD Completion (`HDU 39–61`: `N8–N31`, `~1.69 deg²` cumulative)

Completed the remaining `23` DECam CCDs (`HDU 39–61`) across `6` continuous batches via `scripts/run_batch_and_verify.py` (excluding artifact/null-contaminated `HDU 40 / N9` and `HDU 41 / N10`, leaving `55` clean CCDs across the full `61`-CCD focal plane) with `69`-frame discovery-disjoint Gate A/B verification, `5`-epoch ADES PSV packaging (`scripts/package_hdu39_61.py`, `data/hdu39_61_packaged_summary.csv`, `figures/hdu39_61_cutouts/*.webp`), and JPL `sb_ident.api` (`V <= 28`) clearance (`data/hdu53_56_gate_a_pass.csv`, `data/hdu57_60_gate_a_pass.csv`, `data/hdu39_42_gate_a_pass.csv`, `data/hdu43_46_gate_a_pass.csv`, `data/hdu47_50_gate_a_pass.csv`, `data/hdu51_61_gate_a_pass.csv`), confirming **`7` new Gate A `PASS` KBOs (`KBO0012`–`KBO0018`)** (`data/KBO0012_0018_W84.psv`) and **`23` new Gate A `PASS` sub-km MBAs (`MBA0061`–`MBA0083`)** (`data/MBA_HDU39_61_W84.psv`; pre-checked with `scripts/check_sarc_readiness.py` and published to Skydex [PR #2888](https://github.com/macrogrants/skydex/pull/2888) ahead of MPC submission per the 11 Dec 2026 archival policy; bringing the full `61`-CCD tally across `55` clean CCDs to **`17` KBOs** and **`83` MBAs**, `100` verified objects):

* **New Gate A `PASS` KBOs (`7`):**
  * **`KBO0012` (`HDU 55 / N24 sci_0000`):** `rate = 2.91''/hr`, `z_cal = 8.49`, `min_z_lobo_cal = 6.55`, nearest JPL `(2017 GJ15)` at `184.98''`
  * **`KBO0013` (`HDU 59 / N28 sci_0000`):** `rate = 2.91''/hr`, `z_cal = 14.48`, `min_z_lobo_cal = 12.33`, nearest JPL `431500 (2007 TQ113)` at `161.17''`
  * **`KBO0014` (`HDU 59 / N28 sci_0003`):** `rate = 2.91''/hr`, `z_cal = 8.74`, `min_z_lobo_cal = 7.35`, nearest JPL `(2015 XF441)` at `185.28''`
  * **`KBO0015` (`HDU 60 / N29 sci_0000`):** `rate = 2.20''/hr`, `z_cal = 6.57`, `min_z_lobo_cal = 4.89`, nearest JPL `463357 (2012 SH22)` at `169.35''`
  * **`KBO0016` (`HDU 47 / N16 sci_0000`):** `rate = 2.89''/hr`, `z_cal = 5.74`, `min_z_lobo_cal = 4.50`, nearest JPL `836618 (2012 TN193)` at `249.31''`
  * **`KBO0017` (`HDU 49 / N18 sci_0000`):** `rate = 2.20''/hr`, `z_cal = 9.71`, `min_z_lobo_cal = 7.05`, nearest JPL `189490 (1999 XT217)` at `106.52''`
  * **`KBO0018` (`HDU 49 / N18 sci_0002`):** `rate = 2.20''/hr`, `z_cal = 9.68`, `min_z_lobo_cal = 7.62`, nearest JPL `(2006 UG96)` at `127.33''`
* **New Gate A `PASS` Sub-km MBAs (`23`, `MBA0061`–`MBA0083`):**
  * `HDU 53 / N22`: `MBA0061` (`z_cal = 5.70`)
  * `HDU 55 / N24`: `MBA0062` (`z_cal = 10.16`)
  * `HDU 57 / N26`: `MBA0063`–`MBA0064` (`z_cal = 5.45, 8.91`)
  * `HDU 60 / N29`: `MBA0065`–`MBA0066` (`z_cal = 6.34, 8.61`)
  * `HDU 39 / N8`: `MBA0067` (`z_cal = 5.07`)
  * `HDU 43–45 / N12–N14`: `MBA0068`–`MBA0074` (`z_cal = 5.22–8.25`)
  * `HDU 47–50 / N16–N19`: `MBA0075`–`MBA0080` (`z_cal = 5.07–9.31`)
  * `HDU 51, 61 / N20, N31`: `MBA0081`–`MBA0083` (`z_cal = 5.10–7.49`)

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

Searching the initial 15 frames (`0.58 hr` span) of the photometric `2022-05-26` `S29` sequence across `84` retrograde Main Belt Asteroid velocities ($24\text{–}46''\,\text{hr}^{-1}$) and `84` $180^\circ$-rotated prograde null-control velocities yielded **30 grid peaks collapsing to `6` unique spatial moving objects in the science cone** vs. **`0` detections in the null-control cone** (`data/mba_unique_candidates.csv`).

All 6 candidates were subsequently cleared against **JPL `sb_ident.api`** (`W84`, `2022-05-27 01:05:05 UTC`, $\pm 0.2^\circ$ box, `V <= 28`, returning `26` known small bodies; `data/mba_jpl_clearance.json`) and blindly verified across all **71 consecutive 120 s exposures (`2.89 hr`)** using the independent `2022-05-26` external template (`src/clear_package_mbas.py`, `figures/mba_s29_verification.png`). **All 6/6 (`MBA0001`–`MBA0006`) are confirmed uncataloged faint sub-km MBAs** (`S/N = 13.04–22.61`, `87%–97%` positive epochs, 5-epoch ADES PSV packaged in `data/MBA_S29_W84.psv` and `data/mpc_MBA_S29.obs`, and **submitted live to the IAU Minor Planet Center** under Submission ID `2026-12-10T14:38:01.663_0000COXM`, status `valid`, 0 warnings/errors):

| Designation (`ID`) | RA (deg) | Dec (deg) | Rate ($''\,\text{hr}^{-1}$) | 71f S/N ($\text{S/N}_{\text{clip}}$) | Stationary `(0,0)` S/N | Pos. Epochs | Est. $VR$ (mag) | 5-Epoch RMS | Nearest JPL Object (`W84`, `V<=28`) |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **`MBA0001`** (`sci_0000`) | `214.5762` | `-12.3852` | `27.79` | `22.61` (`22.04`) | `0.00` | `62/71` (`87.3%`) | `25.13` | `0.118''` | `(2016 UF219)` at `212.84''` (`CLEARED`) |
| **`MBA0002`** (`sci_0003`) | `214.6249` | `-12.4460` | `23.37` | `21.68` (`21.02`) | `0.27` | `66/71` (`93.0%`) | `25.18` | `0.288''` | `(2022 EY10)` at `168.62''` (`CLEARED`) |
| **`MBA0003`** (`sci_0008`) | `214.6648` | `-12.4243` | `25.25` | `16.25` (`15.72`) | `3.44` | `69/71` (`97.2%`) | `25.64` | `0.204''` | `(2022 EY10)` at `77.76''` (`CLEARED`) |
| **`MBA0004`** (`sci_0011`) | `214.5905` | `-12.3784` | `30.28` | `13.04` (`12.64`) | `-1.95` | `67/71` (`94.4%`) | `25.96` | `0.166''` | `(2016 UF219)` at `157.20''` (`CLEARED`) |
| **`MBA0005`** (`sci_0021`) | `214.7413` | `-12.3627` | `24.22` | `13.24` (`12.89`) | `3.18` | `63/71` (`88.7%`) | `25.87` | `0.407''` | `44910 (1999 VX24)` at `278.29''` (`CLEARED`) |
| **`MBA0006`** (`sci_0026`) | `214.6517` | `-12.3589` | `22.47` | `13.55` (`13.18`) | `2.99` | `68/71` (`95.8%`) | `25.91` | `0.000''` | `(2014 WC171)` at `65.23''` (`CLEARED`) |

---

## 4. Referee Gates (Disjoint Recovery, Covariance Calibration & Completeness)

Implemented in `src/referee_gates.py` (`reports/gate_ab_results.json`, `reports/gate_c_results.json`, `figures/referee_gates_completeness.png`):

* **Gate B (Shared-Template Blank-Track Covariance, `260` independent tracks per stratum):**
  * Slow-moving KBOs reusing the 3-frame `2022-05-26` template exhibit a `2.0–2.3×` empirical variance inflation from shared-template spatial covariance (`HDU2_KBO_51f`: `std_z = 2.310`, `median_lag1_rho = 0.204`, `effective_area = 0.03484 deg²`; `HDU1_KBO_51f`: `std_z = 2.035`, `median_lag1_rho = 0.176`, `effective_area = 0.03469 deg²`), whereas fast-moving MBAs cross uncorrelated pixels per frame (`HDU1_MBA_56f`: `std_z = 1.093`, `median_lag1_rho = 0.012`).
* **Gate A (Discovery-Disjoint Held-Out Forced Flux, `0` shared discovery exposures):**
  * **`KBO0001` (`48` valid / `51` unseen frames):** `z_raw = 12.81` → covariance-calibrated **`z_cal = 5.54`**, `min_z_lobo_cal = 3.91` → **`PASS`** (solar elongation `151.26°`, circular `32.3 AU`, bound-orbit `26.5–39.4 AU`).
  * **`KBO0002` (`37` valid / `51` unseen frames):** `z_raw = 8.31` → covariance-calibrated **`z_cal = 4.09`**, `min_z_lobo_cal = 3.04` → **`FAIL`** under the strict `5σ` Gate A bar (solar elongation `151.10°`, circular `47.1 AU`, bound-orbit `38.6–57.4 AU`; flagged as an unconfirmed `4.09σ` calibrated candidate pending deeper follow-up).
  * **`MBA0001`–`MBA0006` (`30–46` valid / `46–56` unseen frames):** All `6/6` **`PASS`** (`z_cal = 8.90–15.84`, `min_z_lobo_cal = 6.73–13.77`).
* **Gate C (`20`-Cone Multi-Rotation Nulls & `1,400` Raw-Frame Injections):**
  * `20` rotated null cones (`3.0''/hr`) yielded `1` raw survivor (`0.05`/cone, dossier tier `PASS`; survey tier `UNDERPOWERED` `< 60` cones).
  * Raw-frame injections (`100` per bin, 95% Wilson CI width `<= 0.189`) yield `VR = 25.8` completeness of `61%` (`[51.2%, 70.0%]`) for KBOs (`3''/hr`) and `63%` (`[53.2%, 71.8%]`) for MBAs (`26''/hr`), dropping to `33%–35%` at `VR = 26.0`.

---

## 5. Archival Linking Search (`2019–2024` DEEP Epochs)

Querying the NOIRLab Astro Data Archive (`src/search_linking_epochs.py`, `2,225` exposures across `87` night/filter groups) and propagating the bound-orbit families of `KBO0001` and `KBO0002` identified **`2021-05-16`** (`2019A-0337`, `94` exposures at `214.136°, -12.092°` + `79` exposures at `215.342°, -13.429°`), **`2021-05-10`** (`102` exposures), and **`2019-04-01/03`** (`111–123` exposures) as overlapping `KBO0001`/`KBO0002` (`data/archival_linking_nights.csv`, `data/archival_linking_candidates.csv`).

* **Pilot search of `2021-05-16` (`HDU 15 / S16`, `40` frames / `1.62 hr`, `FWHM = 4.13 px` / `1.09"`):** Covers `KBO0002`'s near-circular `47–49 AU` 1-year backward prediction (`213.95°–214.19°, -11.69° to -11.77°`). Searching `30` science vs. `30` null velocities yielded `10` science vs. `6` null candidates (`data/linking_20210516_hdu15_candidates.csv`), led by a bright, clean uncataloged KBO-like object **`link21_sci_0000`**:
  * **`link21_sci_0000` (`2021-05-17 00:00:29 UTC`):** `RA = 214.12023°`, `Dec = -11.71528°`, **`S/N = 14.04`** (`clipped = 13.53`), **`39/40` (`97.5%`) positive epochs**, **`-0.18σ` stationary `(0,0)`**, `VR = 25.27`, rate `2.870''/hr` (`dRA*cosDec = -2.766''/hr, dDec = +0.765''/hr`; solar elongation `159.69°`, circular `40.2 AU`, bound-orbit `33.0–49.1 AU`), and **`0` matches within `326.44''` in JPL `sb_ident.api` (`W84`, `V <= 28`)** ([verification figure](figures/link21_sci0000_verification.png)).
  * **Gate A/B disjoint verification (`reports/link21_gate_ab_results.json`):** Using `3` disjoint start-of-night frames (`23:18–23:23 UTC`) as an external template and the `37` late unseen frames (`01:40–03:09 UTC`, `34` valid) as the held-out set, `260` rate-matched blank tracks measured `sigma_emp = 2.624` (`median_lag1_rho = 0.244`, `effective_area = 0.03893 deg²`). Forced-flux recovery on the frozen track gave **`z_raw = 9.39`** → covariance-calibrated **`z_cal = 3.58`** (`min_z_lobo_cal = 2.65`), flagging `link21_sci_0000` below the strict `5σ` Gate A bar (`FAIL` — held back from MPC submission).
  * **Linking assessment:** Although `link21_sci_0000` sits within `2'` of `KBO0002`'s circular 2021 position, a 2-epoch Keplerian boundary-value fit between `link21_sci_0000` (`2.870''/hr`, `VR = 25.27`) and `KBO0002` (`2.295''/hr`, `VR = 25.83`) requires a near-parabolic `v / v_circ = 1.32` orbit (`0.334''/hr` rate residual). We therefore treat `link21_sci_0000` as a **distinct uncataloged `~40 AU` KBO-like candidate** (`54` additional `2021-05-16` exposures remain available for Gate A/B disjoint verification), while `KBO0001` and `KBO0002` remain unlinked single-night tracklets.

---

## 6. Live Multimodal Vetting Benchmark (`gemini-embedding-2` + `gemini-decision-1`)

Evaluated `src/benchmark_vetting.py` (`src/vetting.py` updated to match `google.genai._gaos` `decisions` `ImageContent`/`TextContent`/`criteria` schema) across `9` labeled real-sky DECam cutouts (`7` `REAL`: `KBO0001`, `KBO0002`, `link21_sci_0000`, `MBA0001`–`MBA0004`; `2` `ARTIFACT`: rejected `sci_0005` stationary residual and `null_0008` bright-star halo; `reports/vetting_benchmark.csv`, `reports/vetting_benchmark_summary.json`):

* **`gemini-embedding-2` (`embedding_real_sim > embedding_art_sim`):** **`9/9` (`100%` precision, `100%` recall, `F1 = 1.000`)** — every `REAL` candidate scored higher similarity to real injected KBO prototypes (`0.7820–0.8151`) than to the halo artifact prototype (`0.7373–0.8004`), while both `ARTIFACT`s scored higher similarity to the artifact prototype (`0.7764 > 0.7637` for `sci_0005`; `0.9454 > 0.8329` for `null_0008`).
* **`gemini-decision-1` (`artifact_class == 'real_point_source'`):** **`100%` precision (`0` false positives), `71.4%` recall (`5/7`), `F1 = 0.833`** — cleanly rejected both `sci_0005` (`bad_column_or_detector_artifact`, `noul_real_prob = 0.292`) and `null_0008` (`bad_column_or_detector_artifact`, `noul_real_prob = 0.178`), while flagging the two edge-masked 15-frame MBA stamps (`MBA0001`, `MBA0002`) as low-confidence streak/cosmic-ray candidates (`class_conf = 0.35–0.41`).

---

## 7. JWST NIRCam Deep-Field Pilot (UNCOVER `PID 2561`, `F115W` `nrcb1`)

Executed the L2-centric JWST shift-and-stack pilot (`src/jwst_pilot.py`, using `jwst_l2_apparent_rate_arcsec_per_hr` in `src/shift_stack.py`) on `16` consecutive `jw02561-o003_t006_nircam_clear-f115w` `_cal.fits` exposures (`nrcb1`, `1.88 GB`, `7.54 hr` span, `0.031''/px`, `FWHM = 1.80 px`, `ab_zp = 28.033`, `0.843 arcmin²` unmasked, $\beta = -29.03^\circ$, solar elongation `113.53°`, L2 velocity grid `[-0.20, +1.18]''/hr`):

* **Science vs. Null Control:** `1` science vs. `1` $180^\circ$-rotated null-control candidate above raw `S/N = 7.0` (`data/jwst_uncover_candidates.csv`) — zero excess moving detections above background in this `0.843 arcmin²` high-latitude chip.
* **Gate B Blank-Track Calibration (`240` tracks on `nrcb1`):** Measured `mean_z = -0.627`, **`std_z = 1.633`** (`reports/jwst_uncover_gate_b.json`), confirming non-unit shared-template covariance and Abell 2744 intracluster background structure on JWST NIRCam.
* **Raw-Frame Completeness (`700` trials, `F115W = 26.5–29.5`):** Injecting synthetic PSFs prior to `split_half` subtraction and static masking (`bright_star_sigma = 5.0`, which masks bright `26.5–27.0` slow movers as static sources) yields **`82%` at `F115W = 27.5`**, **`90%` at `F115W = 28.0`**, **`84%` at `F115W = 28.5`**, **`82%` at `F115W = 29.0`**, and **`78%` at `F115W = 29.5`** AB mag (`95%` Wilson CI `68.9%–85.0%`; `figures/jwst_uncover_completeness.png`).

### 7.1 Low-Ecliptic-Latitude JWST NIRCam Expansion (`ECLIPTIC-RA80` `PID 1063` & `J1030+0524-Tile-2` `PID 1243`)

To test the L2 shift-and-stack pipeline inside the ecliptic plane ($|\beta| < 5^\circ$), we queried MAST for public multi-exposure JWST NIRCam visits and processed two `nrcb1` sequences (`src/jwst_pilot.py`, excluding stationary $|v| < 0.30''\,\text{hr}^{-1}$ bins):

* **`ECLIPTIC-RA80` (`jw01063-o103_t005_nircam_clear-f115w`, `PID 1063`, $\beta = -0.47^\circ$, $b = +27.04^\circ$):** `17` consecutive `F115W` exposures (`311.37 s` each, `2.03 hr` span, `2.00 GB`, solar elongation `113.78°`, L2 rate range `[+0.54, +1.21]''/hr`, `ab_zp = 28.029`, `0.580 arcmin²` unmasked). Gate B blank-track calibration (`223` tracks) measured `mean_z = -0.610` and `std_z = 1.627` (`FAIL`; `reports/jwst_ecliptic_ra80_gate_b.json`) due to Galactic-plane stellar PSF wings, yielding `18` science vs. `31` null-control candidates (`data/jwst_ecliptic_ra80_candidates.csv`, `0` candidates with $z_{\text{cal}} \ge 7.0$, `0` detection excess).
* **`J1030+0524-Tile-2` (`jw01243-o013_t007_nircam_clear-f200w`, `PID 1243`, `8` short-wavelength detectors `nrca1`–`nrca4`, `nrcb1`–`nrcb4`, $\beta = -3.64^\circ\text{ to }-3.71^\circ$, $b = +50.06^\circ$):** `15` consecutive `F200W` exposures per detector (`1.97 hr` span, solar elongation `92.52°–92.54°`, L2 rate range `[-0.92, -0.12]''/hr`, `ab_zp = 27.99–28.03`, `0.791–0.825 arcmin²` unmasked per chip, **`6.473 arcmin²` / `0.001798 deg²` cumulative**; `scripts/run_jwst_multidetector.py`). Moving to high Galactic latitude restored near-unit noise across all `8` detectors (`std_z = 0.974–1.165`, `mean_z = -0.677 to -0.194` across `1,920` blank tracks; `data/jwst_j1030_all8_summary.csv`, `reports/jwst_j1030_*_gate_b.json`) and yielded `0` science vs. `0` null-control candidates across the full mosaic (`data/jwst_j1030_all8_candidates.csv`). Raw-frame injection trials on `nrcb1` (`700` trials across `26.5–29.5` AB mag) recovered **`87%` at `27.5`**, **`88%` at `28.0`**, **`95%` at `28.5`**, **`96%` at `29.0`**, and **`51%` at `29.5` AB mag** (`95%` Wilson CI `41.3%–60.6%`; `figures/jwst_j1030_completeness.png`), implying a 95% Poisson upper limit of $< 1,738\,\text{deg}^{-2}$ at `F200W <= 29.0` AB mag.

---

## 8. Caveats & Open Follow-Up

* **Short-arc orbit degeneracy:** A single 2–6 hour sequence constrains the sky-plane angular rate $(\dot{\alpha}\cos\delta, \dot{\delta})$ and gives an approximate heliocentric distance $d$, but cannot uniquely determine orbital eccentricity or inclination without multi-night recovery.
* **Trailing loss for MBAs:** Fast-moving Main Belt Asteroids ($\sim 25\text{–}40''\,\text{hr}^{-1}$) can trail across multiple pixels within a single 120–300 s exposure, reducing point-source matched-filter efficiency compared with slower KBOs ($1\text{–}5''\,\text{hr}^{-1}$).
* **JWST parallax geometry:** JWST orbits the Sun–Earth L2 point rather than Earth's surface, so ephemeris cross-matching and opposition-rate conversions for NIRCam visits must use L2-centric geometry via JPL Horizons.

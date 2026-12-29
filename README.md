# Unexplained Single Dimming Event in Kepler Q13: KIC 7269493 (Kepler-1027) at 1244.11 BKJD

## Summary

This repository documents an uncatalogued, isolated, flat-bottomed dimming event in *Kepler* Quarter 13 long-cadence photometry of **KIC 7269493** (*Kepler-1027* / *KOI-1961*, `Gaia DR3 2102600488143944192`, `TIC 158552426`) centered near **`t_c = 1244.11 BKJD`** (`BJD 2456077.11`, `MJD 56076.61`, `2012-05-29 ~14:38 UTC`).

To be clear from the outset: **this is an unexplained single dimming event, not a confirmed exoplanet discovery.** Because it occurred only once across the *Kepler* baseline, its orbital period is unknown and its nature (eccentric or grazing planet, diluted eclipsing binary in the inner stellar pair, or an unflagged rare instrumental glitch) remains open.

## Target & Known System Context

- **Coordinates:** `RA = 287.57117 deg`, `Dec = +42.81382 deg` (`d ≈ 402–410 pc`)
- **Stellar parameters (catalog):** `R_* = 0.824 R_sun`, `log g = 4.578`, `rho_* = 1.6752 rho_sun`
- **Known multiplicity:** Hierarchical triple `AB–C`. The inner binary `AB` has separation `45–47 mas` (2021–2022), `a = 11.5 AU`, `P ≈ 27.5 yr`, `e ≈ 0.79`, `T_eff = 5350 / 5140 K`, and `delta_m = 0.0–0.4 mag` at `832 nm` (nearly equal brightness). An outer companion `C` lies at `~7,644 AU`.
- **Known transit signals:**
  - `Kepler-1027 b` (`K01961.01`, confirmed): `P = 1.907810683 d`, `t0 = 131.63784 BKJD`, `dur = 1.8707 h`, `depth = 120.5 ppm`, `R_p = 0.89 R_earth`. The `1244.11 BKJD` event falls `+5.24 h` after its nearest ephemeris and is roughly 5× deeper.
  - `K01961.02` (catalogued false positive): `P = 76.642481 d`, `t0 = 143.224 BKJD`, `depth = 64.5 ppm`. Nearest phase offset from `1244.11 BKJD` is `+27.89 d`.
- **Catalog & literature checks:** Absent from NASA Exoplanet Archive `DR25 KOI`, `DR25 TCE`, `PSComp`, and `cumulative KOI` tables, and absent from the published single-transit catalogs in Uehara et al. (2016), Foreman-Mackey et al. (2016), Kawahara & Masuda (2019), and Herman et al. (2019).

## Why It Was Absent from Earlier Pipeline Survivor Lists

In the earlier `v2` run of our survey (`14,611` raw events across `124` stars; `492` passing), this event **was** detected at `t_c = 1244.122 BKJD` (`dur = 4.0 h`, `n_in = 7`, `depth = 731.6 ppm`, `shape_ok = True`), but rejected (`pass = False`, `snr = 5.83 < 8.0`) because the empirical noise window included the dip itself (`sigma_emp = 125.5 ppm` vs. `~36–40 ppm` clean baseline). After fixing self-contaminated noise estimation in `v3` (`153` input targets, `138` valid dwarfs with `R_* < 2 R_sun`, `294` real / `149` inverted raw orphan detections, `5` real / `4` inverted after `gp_vet`), this event was the sole surviving candidate after TPF, quality-flag, and multi-neighbor vetting (`0/4` inverted survived).

## Summary of Vetting Checks

### 1. Light Curve, Depth, and Raw SAP Step Check
- **Event timing:** Q13 Month 2, `~19.6 h` before the M2→M3 Earth-point downlink gap (`2012-05-30 10:15 UTC`).
- **Consistency between `PDCSAP` and `SAP`:** `637.2 ppm` (`18.07 sigma`) in `PDCSAP` vs. `637.6 ppm` (`17.35 sigma`) in `SAP` (measured in the Q13 neighbor script). Inside the core flat bottom (`7` unflagged `SAP_QUALITY = 0` cadences), mean depth is `-745.8 ± 71.5 ppm` (median `-759.9 ppm`). One in-window cadence (`1244.183 BKJD`) carries `SAP_QUALITY = 8192` (cosmic ray) at `-511.1 ppm`.
- **Raw `SAP` baseline recovery (no detrending, relative to Q13 median):**
  - Before (`[-1.0, -0.15] d`, `n = 35`): `+1705 ppm`
  - During (`|t - t_c| <= dur/2`, `n = 6`): `+1011 ppm`
  - After (`[+0.15, +1.0] d`, `n = 29`): `+1771 ppm`

### 2. Flat-Bottom (U) vs. V-Shape Test (2D Grid Search)
Using a `15×` cadence-smeared (`29.424 min`) 2D grid search in `(t_c, dur_h)` on raw `SAP` (solving `[c0, c1, depth]` analytically to avoid zero-gradient stalling on discontinuous box models), a flat-bottomed box (**U**) strongly outperforms a pure triangle (**V**):
- **`q == 0` only (excluding `1244.183`, `n = 39`):** `U` fits `t_c = 1244.1090`, `dur = 5.10 h`, `depth = 671.8 ppm`, `chi2 = 45.80/34` (`chi2_red = 1.347`) vs. `V` `dur = 6.85 h`, `depth = 826.3 ppm`, `chi2 = 95.77/34` (`chi2_red = 2.817`) → **`Delta_chi2 (V - U) = +49.96`** (`+37.14`, `~6.1 sigma` equivalent if errors are conservatively rescaled by `sqrt(chi2_red,U) = 1.16`).
- **Including `qual = 8192` (`n = 42`):** `U` fits `t_c = 1244.1310`, `dur = 4.05 h`, `depth = 638.9 ppm`, `chi2 = 57.12/37` vs. `V` `chi2 = 102.28/37` → **`Delta_chi2 (V - U) = +45.16`** (`+29.25` after conservative rescaling).

### 3. Same-Channel & Field Neighbor Controls (Q13)
- **General 10-neighbor Q13 check:** `8/10` flat (`-61.2` to `+17.6 ppm`); `KIC 10748390` (`HAT-P-11 b`) was mid-transit on ephemeris; `KIC 4278221` (`KOI-1615.01`) was a marginal `3.63 sigma` outlier.
- **Same-channel Q13 check (Module 8, Output 2 / Channel 22, `0.104°–0.415°` away):** All `10/10` nearby KOI hosts without known transits in the window were clean (`pdc_snr ∈ [-3.89, +2.96]`, `sap_snr ∈ [-3.71, +1.67]`).
- *(Context: the same 10-neighbor test immediately rejected another v3 survivor, `KIC 11853905` at `1301.25 BKJD` in Q14, where `6/10` neighbors dipped simultaneously at `+5.9 sigma` to `+26.8 sigma`.)*

### 4. Q13 TPF Pixel-Level & Rolling-Band Checks
- **Rolling band (`RB_LEVEL`) and background (`FLUX_BKG`):** Because Channel 22 is a known rolling-band detector, we inspected the Q13 TPF directly. `RB_LEVEL_MED` stayed flat across the event (`0.492 → 0.499 → 0.452 sigma`), and `FLUX_BKG` drifted smoothly (`162.77 → 162.63 → 162.31 e-/s/pix`). Non-optimal row `y=4` dropped by only `-0.438 e-/s/pix` (equivalent to `9.0%` of the `-58.39 e-/s` total aperture loss if applied additively across 12 pixels).
- **Time-detrended difference image (`D_detrend`, linear per-pixel trend removed from `0.25 <= |t - t_c| <= 1.5 d`, `q == 0`):** An initial naive baseline (`43` before vs. `14` after cadences) created a `~0.0006–0.0010 px` DVA-drift dipole that blew up an unclipped signed centroid. After removing the per-pixel linear time trend, the dipole disappears and the dimming peaks squarely on the target star (`(x=2, y=2) = +28.67 e-/s`, `(3,2) = +21.55 e-/s`):
  - Pure on-target transit (`f * I_direct`): `f = +726.9 ppm`, **`R^2 = 0.9095`**, `RMS = 2.86 e-/s`.
  - Pure background source at `(2, 1)`: **`R^2 = -0.2654`**, `RMS = 10.70 e-/s` (ruled out).
  - On-target + rigid PSF shift: `f = +788.6 ppm`, **`|d| = 0.00008 px`**, **`R^2 = 0.9869`**, `RMS = 1.09 e-/s`.
- **100 random event-free Q13 null windows:** Clipped `>0` centroid offset for `1244.11 BKJD` is **`0.1218 px` (`0.485"`)** vs. null median **`0.4822 px` (`1.919"`)** (`95th = 0.7637 px`). PSF shift magnitude is **`0.00008 px`** vs. null median **`0.00015 px`** (`95th = 0.00029 px`).

### 5. Full-Mission (`Q0–Q17`) Dip/Spike Symmetry Scan
Scanning all *Kepler* quarters (`q == 0`, `Kepler-1027 b` masked, Savitzky-Golay `101`-cadence detrending, `4.0–5.0 h` sliding boxcar, `±600 ppm` threshold) yields **5 independent dip episodes** (13 deduplicated rows due to `0.5 d` spacing) and **3 spike episodes** (6 rows):
- **Spikes (`>= +600 ppm`):** Zero isolated spikes appear in both `PDCSAP` and `SAP` away from gaps (`Q6 629.31` is `0.017 d` from a gap; `Q11 1044.1–1045.9` and `Q14 1289.3` are `PDCSAP`-only artifacts with `+69..+105 ppm` in `SAP`).
- **Dips (`<= -600 ppm`):** `Q3` (`342.9–343.6`) and `Q9` (`833.8–835.4`) are decaying post-gap recoveries (`dist_gap = 0.018–0.041 d`). `Q11` (`1077.7–1079.3`, `dist_gap = 5.12–6.73 d`) and `Q15` (`1459.9–1461.0`, `dist_gap = 0.29–1.41 d`) are broad `1.2–1.6 d` troughs separated by `381.7 d` (~1 *Kepler* year, same CCD channel — requiring separate detector/spot inspection). **`1244.11 BKJD` (Q13) is the only isolated single-epoch dip** (`-604.3 ppm` `PDC` / `-597.4 ppm` `SAP` at `Box = 4.5 h`, `dist_gap = 0.806 d`; it drops just below the `-600 ppm` boxcar cut at `Box = 5.0 h`).

## Open Caveats & Why This Is Not Yet a Planet

1. **Single transit:** With no repeat event across `[20, 1400] d` (outside 3 individually checked and rejected phase aliases), no orbital period is determined.
2. **Duration vs. flat-bottom tension:** For `rho_* = 1.6752 rho_sun` at `P = 500 d`, a central circular orbit expects `12.14 h`. A `4.05–5.10 h` duration requires either high eccentricity at periastron (`e_min ≈ 0.70–0.81` for `b = 0`) or a near-grazing circular orbit (`b ≈ 0.91–0.94`, which sits in tension with the flat-bottomed `U` fit).
3. **Unresolved inner binary (`AB`):** At `3.98"/px`, *Kepler* TPF difference imaging cannot distinguish between `Kepler-1027 A` and `B` (`45–47 mas ≈ 0.011 px`). Dilution from `B` (`delta_m = 0.0–0.4 mag`) implies either a `~3.2–3.5 R_earth` planet (if planetary) or a `~1500 ppm` diluted eclipse on `B`.
4. **Remaining checks:** `Q11 (1078.7)` and `Q15 (1460.4)` broad troughs have not yet been audited at the TPF/neighbor level; `RB_LEVEL` at `>= 6 h` durations and full tables of Wang et al. (2015) / Sandford et al. (2019) remain unchecked.

## Acknowledgments

Analysis and diagnostic scripts were developed and run using **Google Antigravity** (mobile workflow), with independent cross-checks performed via multi-agent code, ephemeris, and literature audits. *Kepler* data were obtained from the Mikulski Archive for Space Telescopes (MAST) and the NASA Exoplanet Archive.

## Contact

Saber Attafi — `numops08@gmail.com` · GitHub: `https://github.com/saber-attafi/kic7269493-single-transit`

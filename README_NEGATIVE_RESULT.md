# Gaia DR4-Guided Conjunction-Timed SLB & Long-Period EB Pilot — Negative Result (Section 4 Gate)

## Outcome & Verdicts

Following the pre-registered Section 4 testable-target count gate (`PRE_REGISTRATION_gaia_slb_(1).txt`, locked in `run_manifest.json`), **both surveys trigger the stopping rule (`N_testable < 10`)**:

| Survey | `N_testable` (unique `source_id`) | `N_testable_pairs` | Threshold | Verdict |
|---|---:|---:|---|---|
| **K2** | **1** | 2 | `< 10` | **STOP** |
| **Prime Kepler** | **0** | 0 | `< 10` | **STOP** |

Per the pre-registration, no conjunction-timed search, injection test, or aperture photometry was performed on either survey.

## Locked Rules (`run_manifest.json`)

- **Survey order**: K2 executed and saved completely before Prime Kepler started.
- **Crossmatch cut**: `phot_g_mean_mag > 14.5` OR `4.0 <= ang_dist <= 20.0 arcsec` on `gaia-kepler.fun` DR4 20″ crossmatch tables (`k2_dr4_20arcsec.fits`, `kepler_dr4_20arcsec.fits`, streamed with `memmap=True`).
- **Known-issues scrub** (fetched 2026-12-29 from `cosmos.esa.int/web/gaia/dr4-known-issues`, deduplicated in `known_issues/known_issues_summary.json`):
  - `NSSEclipsingSpectroSBxExcludedSrcs`: 560 unique `source_id`s
  - `SourceEnvSpuriousSources`: 942 unique `source_id`s
  - `NSSSpuriousSrcRVStwobodyorbit`: 111,363 unique `source_id`s
  - Combined deduplicated total: **112,862** unique `source_id`s
- **Orbital cuts**:
  - `period > 20.0` days
  - `|cos i| < 0.05` (Campbell `inclination` directly; Thiele-Innes `A,B,F,G` fallback; pre-declared separate category `eclipse_time_only_no_inc` if no inclination and eclipse times present)
- **Conjunction epochs & time conversion**:
  - Eclipse solutions: `eclipse_time_primary/secondary + n * period`
  - Astrometric/spectroscopic: true anomaly `nu = pi/2 - omega` and `3*pi/2 - omega`, solved via Kepler's equation
  - `gaia_source.ref_epoch = J2017.5 = JD 2457936.875` (TCB) converted to BKJD (`BJD_TDB - 2454833.0`) via `astropy.time` (`scale='tcb' -> .tdb.jd`)
- **Uncertainty propagation**: 5,000 Monte Carlo draws from the full correlation matrix reconstructed from `correlations` (column-major upper triangle, indexed by `bit_index` per live schema and DR4 datamodel). Positive-definiteness checked on active parameters; non-PD solutions dropped and counted (`0` dropped in both surveys).
- **Four testable flags** (strictly using TPF `TIME`, `QUALITY`, aperture HDU, and WCS only):
  1. `in_tpf_mask`: Gaia DR4 `(ra, dec)` propagated from J2017.5 to the TPF median observation epoch via `pmra, pmdec` falls inside `(aperture & 1) > 0`.
  2. `conj_in_tpf_span`: ≥ 1 predicted conjunction inside the TPF `TIME` span.
  3. `coverage_ge_50pct`: fraction of `QUALITY == 0` cadences in `[t_N - 3.5*12h, t_N + 3.5*12h]` (`±1.75 d`) ≥ 0.5.
  4. `prob_in_window_ge_90pct`: fraction of MC conjunction draws falling within ±0.5 cadence of a valid `QUALITY == 0` timestamp in `[t_N - 3.5*12h, t_N + 3.5*12h]` ≥ 0.9.
  - `testable = all four True`.

## Funnels Summary

Full counts are in `k2_funnel.json`, `kepler_funnel.json`, and per-`solution_type` breakdowns in `solution_type_funnel.csv`.

| Stage | K2 | Prime Kepler |
|---|---:|---:|
| Total crossmatch rows | 1,966,512 | 1,381,486 |
| After `G > 14.5 OR 4" ≤ sep ≤ 20"` | 1,774,528 | 1,286,266 |
| After known-issues scrub | 1,774,422 (−106) | 1,286,198 (−68) |
| Has `two_body_orbit` (unique `source_id`s) | 6,925 (6,669) | 10,981 (9,546) |
| `gaiadr4.nss_two_body_orbit` rows fetched | 7,506 (6,669) | 9,786 (9,546) |
| After `period > 20 d` | 6,271 | 8,786 |
| After `\|cos i\| < 0.05` | 310 | 403 |
| Dropped: no inc & no eclipse time | 87 | 163 |
| Dropped: non-PD covariance | 0 | 0 |
| Other Step 4–5 drops | `bad_period_error`: 1; `no_conj_in_mission_span`: 1 | `no_conj_in_mission_span`: 6 |
| Candidates with MC conjunctions (unique targets) | 324 (288 EPICs) | 464 (454 KICs) |
| Pairs with downloaded TPF | 323 / 324 | 464 / 464 |
| `in_tpf_mask` | 303 | 340 |
| `conj_in_tpf_span` | 84 | 428 |
| `coverage_ge_50pct` | 75 | 421 |
| `prob_in_window_ge_90pct` | 2 | 2 *(failed `in_tpf_mask`)* |
| **`N_testable` (unique `source_id`s)** | **1 (2 pairs)** | **0 (0 pairs)** |
| **Verdict** | **STOP** | **STOP** |

### `EclipsingBinary` (Reported Separately)
- **K2**: 980 fetched → 6 with `period > 20 d` → 1 passed `|cos i| < 0.05` → 0 MC conjunctions (dropped for `bad_period_error`).
- **Prime Kepler**: 832 fetched → 0 with `period > 20 d`.

## Why Both Surveys Failed the Gate (`sigma_T` vs `±1.75 d` Window)

The binding bottleneck is the Gaia DR4 orbital conjunction timing uncertainty `sigma_T` relative to the fixed `±1.75 d` (`±3.5 × 12 h`) evaluation window:

- **K2** (overlapping Gaia DR4 epoch 2014–2018): among pairs passing `in_tpf_mask`, `conj_in_tpf_span`, and `coverage_ge_50pct` (68 pairs, 55 unique sources), median `sigma_T = 19.9 d` (10th–90th pct: `4.8–126.7 d`). Only **1** unique source (`source_id = 3409167743315759744`, EPIC `247388710`, C13, `P = 71.023 d`, `sigma_T = 0.63 d`, `prob_in_window = 0.900–0.903`, `Orbital` + `OrbitalAlternative`) passed all four flags.
- **Prime Kepler** (2009–2013, extrapolated backward from J2017.5): among pairs passing `in_tpf_mask`, `conj_in_tpf_span`, and `coverage_ge_50pct` (303 pairs, 283 unique sources), median `sigma_T = 51.4 d` (10th–90th pct: `11.6–568.8 d`). The tightest system inside a TPF mask is KIC `6137681` / `source_id = 2077028046709622912` (`sigma_T = 2.34 d`, `prob_in_window = 0.529`). The two Kepler rows with `prob_in_window >= 0.90` fell outside the downloaded TPF pixel masks.

## Limitations

1. **`prob_in_window` definition**: Defined as the fraction of 5,000 MC conjunction draws falling within `±0.5` long-cadence (`±14.712 min`) of an observed `QUALITY == 0` timestamp inside `[t_N - 1.75 d, t_N + 1.75 d]`. This is a strict point-coverage criterion against discrete observed timestamps rather than a continuous span check.
2. **No eclipse-time error columns in Gaia DR4**: The live `gaiadr4.nss_two_body_orbit` schema does not include `eclipse_time_primary_error` or `eclipse_time_secondary_error`. For eclipsing solutions with finite eclipse times, MC timing uncertainty was propagated from `t_periastron_error`, `ecosw_error`, `esinw_error` (with correlation matrix) plus `period_error`. (In practice, 0 eclipsing solutions survived to Step 6 in either survey.)
3. **1 missing K2 TPF**: Of the 324 K2 candidate pairs, 323 had a downloadable TPF on STScI (`323 / 324`, 99.7%). The 1 missing pair does not alter the K2 verdict (`N_testable = 1`, still well below 10).
4. **Script hash difference between K2 and Kepler**: Logged in `run_manifest.json` (`changelog`). The only changes between K2 start (`d7a2a577...`) and Kepler completion (`36584401...`) were I/O concurrency (`ThreadPoolExecutor(max_workers=12)`) and per-target TPF metadata caching (`checkpoints/{survey}/tpf_meta/`), with zero changes to any science cut, window, or rule.

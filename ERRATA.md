# ERRATA — v1.0.1 (`BACKAPP` Double Background Subtraction)

## Issue
Older Kepler/K2 TPF photometry scripts can double-subtract sky background when the FITS extension header keyword `BACKAPP` is `True` (indicating the target pixel intensity column is already background-subtracted by the Kepler/K2 pipeline), if they unconditionally subtract the separate background column instead of checking `BACKAPP` first.

## What Was Wrong
- When `BACKAPP = True` in `hdu[1].header` (or `hdu[0].header`), the primary pixel time-series column already has background subtracted.
- Subtracting the background column a second time introduces an over-subtraction bias (potentially affecting baseline levels, fractional amplitudes, and background-veto comparisons).

## Affected / Checked Files
- **`gaia_slb_pipeline.py`** (uploaded reference script): Explicitly checks `backapp = bool(hdr1.get("BACKAPP", hdr0.get("BACKAPP", False)))` and uses the already-subtracted column when `backapp` is `True`, avoiding double subtraction.
- **`section4_count.py`** (this Section 4 closeout run): **Not affected.** Strictly reads `TIME`, `QUALITY`, aperture HDU (index 2), and WCS only; never performs photometry or background subtraction.
- **Earlier diagnostic/validation scripts** (uploaded legacy archive outside this closeout run — e.g., `pixel_check_(1).py`, `pixphot_(1).py`, `pix_validate_(1).py`, `diag_7269493_(2).py`, `final_friend_checks_7269493_(2).py`, `deep_vet_(1).py`, `test_koi3278.py`): Not re-executed or re-audited here because they are outside the Section 4 closeout scope and are not staged in the closeout directory.

## Which Numbers Changed
- **Section 4 testable-target counts (`k2_funnel.json`, `kepler_funnel.json`, `solution_type_funnel.csv`, `k2_testable_targets.csv`, `kepler_testable_targets.csv`)**: **NONE changed.** All Section 4 counts depend strictly on catalog orbital parameters, covariance matrices, WCS pixel masks, `TIME`, and `QUALITY` — zero photometric values were read or computed.
- **Earlier photometric/vetting pilot numbers**: Not re-computed in v1.0.1 closeout (no new photometry is permitted under the closeout mandate). Any prior numbers produced by scripts that did not guard against `BACKAPP = True` should be treated as deprecated until re-run with the `BACKAPP` guard.

## Numbers that changed (KOI-3278 / KIC 7269493 pilot)
- KIC 7269493 difference-image centroid shift: 0.1218 pix (before the fix) -> 0.1156 pix (after the fix).
- KOI-3278 positive control (4 h, after the BACKAPP fix only): SNR_comb = +10.07 and Delta_F_comb = +805.3 ppm.
- Later pipeline changes (quadratic baseline, coverage-weighted folding) changed the KOI-3278 numbers again. Those changes are separate from this erratum and are documented in the pre-registration amendment.

## Note on v1.0.0
v1.0.0 was published with the double background subtraction. It is kept unchanged for the record. v1.1.0 supersedes it.

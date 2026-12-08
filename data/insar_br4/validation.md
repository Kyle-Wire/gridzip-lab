# Validation: protocol BR4, run BR4-A

- Protocol: `/home/kylew/c1_pkg/insar_pipeline/review_2026-12-02/protocol_BR4.yaml` (version 1). Not one of the protocols fixed in configs/experiments/README.md: an ad hoc protocol, so these are not experiment results.
- Amendments: A1, dated 8 Oct 2026, before any result. Fixed text: no 'as first fixed' sha256 for this file name in configs/experiments/README.md.
- Product: `/home/kylew/insar_projects/exp_br4_seattle_asc137/mintpy/geo/geo_timeseries_HRRR_demErr.h5`, 124 dates, 20211008 to 20251104.
- Truth: CBLV, ELSR, KTBW, P426, SEAT, SMAI, SSHO, UFDA, WAPO, WAPS, WARM.
- Sampling: median of reliable cells within 100 m, temporal coherence >= 0.4, at least 5 cells and 2 independent radar pixels per date. GNSS: mean of the days within +-3 days of each SAR date.

## Verdict

**fail**: any graded row FAILS, chi_a12_pair included

| row | result | grade |
|---|---|---|
| rate_rmse_dd | rmse 5.3 mm/yr [95% CI 1.83 to 9.09] | usable with stated caveats |
| opera_va1 | - | pass |
| bridge | a bridge is wrong: piece(s) 0, 1 miss the limit; failing piece pairs 0/1 19 of 28 under | fail |
| rate_bias_loo | bias -0.72 mm/yr [95% CI -3.51 to 1.82] | pass |
| uncertainty_calibration | 11 of 11 inside (100%) | pass |
| noise_benchmark | worst 68th percentile 3.53 mm/yr over 8 bins (0.1-50 km) | pass |

Under the protocol as first fixed (amendments set aside): **fail**: any graded row FAILS, chi_a12_pair included

Reported, not graded:

- york_slope: reported, not graded
- rate_correlation: reported, not graded
- series_rmse: reported, not graded
- series_correlation: not testable (no station's GNSS signal exceeds 10 x its daily noise)
- pair_share: reported, not graded
- vertical_secondary: reported, not graded

## Coherence-floor sensitivity (reported beside the primary, never replacing it)

| floor | rate_rmse_dd | opera_va1 | bridge | rate_bias_loo | uncertainty_calibration | noise_benchmark |
|---|---|---|---|---|---|---|
| 0.3 | usable with stated caveats | pass | fail | pass | pass | - |
| 0.5 | pass | pass | pass | pass | pass | - |
| 0.7 | pass | pass | pass | pass | usable with stated caveats | - |

## Read this first

11 rate sites, 6 and 5 by piece: 25 within-piece pairs and 30 bridge pairs. Every statistic is reported with its bootstrap CI; a pass on the point estimate is never reported alone.

## Warnings

- The protocol has 1 dated amendment(s) (A1): every row is reported under the amended protocol and, in validation.json 'version_1', as first fixed
- uncertainty_datum_term (gridzip-lab FINDINGS-13 part K): each station's calibration limit adds the 1-sigma of the leave-one-out datum fitted to the other stations
- bridged_grading components (the bay rule, gridzip-lab FINDINGS-13 part K): every station is graded within its land piece; pairs across pieces are the graded bridge row
- P426: its GNSS steps move its LOS rate by 2.679 mm/yr (over 1; step-corrected less plain fit)
- ELSR: its GNSS steps move its LOS rate by -3.031 mm/yr (over 1; step-corrected less plain fit)

Full detail: `validation.json`; per-date values: `validation_epochs.csv`. Written 2026-12-08 15:20:43.

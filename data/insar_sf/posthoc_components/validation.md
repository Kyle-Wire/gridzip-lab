# Validation: protocol BR3, run BR3-A

- Protocol: `/home/kylew/insar_pipeline_br2/review_2026-12-01/protocol_BR3.yaml` (version 1). Not one of the protocols fixed in configs/experiments/README.md: an ad hoc protocol, so these are not experiment results.
- Product: `/home/kylew/insar_projects/exp_br3_sanfrancisco_asc35/mintpy/geo/geo_timeseries_HRRR_demErr.h5`, 144 dates, 20211001 to 20251109.
- Truth: CADY, CCSF, EBMD, SBRB, TIBB, UCSF.
- Sampling: median of reliable cells within 100 m, temporal coherence >= 0.4, at least 5 cells and 2 independent radar pixels per date. GNSS: mean of the days within +-3 days of each SAR date.

## Verdict

**fail**: any graded row FAILS, chi_a12_pair included

| row | result | grade |
|---|---|---|
| rate_rmse_dd | rmse 2.08 mm/yr [95% CI 0.952 to 3.01] | pass |
| opera_va1 | - | pass |
| rate_bias_loo | bias -0.14 mm/yr [95% CI -1.91 to 1.49] | pass |
| uncertainty_calibration | 2 of 4 inside (50%) | fail |
| noise_benchmark | worst 68th percentile 2.30 mm/yr over 8 bins (0.1-50 km) | pass |
| bridge | every piece pair meets the limit (3 piece pair(s)) | pass |

Reported, not graded:

- york_slope: reported, not graded
- rate_correlation: reported, not graded
- series_rmse: reported, not graded
- series_correlation: reported, not graded
- pair_share: reported, not graded
- vertical_secondary: reported, not graded

## Coherence-floor sensitivity (reported beside the primary, never replacing it)

| floor | rate_rmse_dd | opera_va1 | rate_bias_loo | uncertainty_calibration | noise_benchmark | bridge |
|---|---|---|---|---|---|---|
| 0.3 | pass | pass | pass | fail | - | pass |
| 0.5 | pass | pass | pass | fail | - | pass |
| 0.7 | pass | pass | pass | fail | - | pass |

## Read this first

6 rate sites: the 95% CI on an RMSE runs from about 0.62x to 2.45x the estimate (chi-square, 5 dof). Every statistic is reported with its bootstrap CI; a pass on the point estimate is never reported alone.

## Warnings

- bridged_grading components (the bay rule, gridzip-lab FINDINGS-13 part K): every station is graded within its land piece; pairs across pieces are the graded bridge row
- SBRB (ngl): the record ends 2023-10-31, before the window does; its comparisons stop there
- CADY: its GNSS steps move its LOS rate by -1.614 mm/yr (over 1; step-corrected less plain fit)
- EBMD: its GNSS steps move its LOS rate by -4.02 mm/yr (over 1; step-corrected less plain fit)

Full detail: `validation.json`; per-date values: `validation_epochs.csv`. Written 2026-12-02 12:25:08.

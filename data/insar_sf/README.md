# BR3 San Francisco, run A (insar_pipeline protocol_BR3.yaml)

Public test site: San Francisco Bay, California (Sentinel-1 ascending track 35, IW2, 2021-10-01 to 2025-11-15).
Protocol `review_2026-12-01/protocol_BR3.yaml` (insar_pipeline branch br3-sf, on PR #24), fixed 1 Dec 2026 before any SAR of the site was read, sha256 85c95f9b5af0ffb05c2e272de50c284428f053b4846924b9dc839e0806689869. One look: graded once, no tuning afterwards. CPU only.

**Route verdict:** not_reached - no route verdict: rate_rmse_dd, opera_va1, rate_bias_loo, uncertainty_calibration not graded

**Bridged cells:** 1854788

| row | graded | grade | metrics | every cell counted |
|---|---|---|---|---|
| rate_rmse_dd | yes | not_testable | rmse None, n 0 | pass |
| opera_va1 | yes | not_testable | n 0, bins_failing 0, pairs_beyond_km 0 | pass |
| rate_bias_loo | yes | not_testable | abs_bias None, bias None, n 0 | pass |
| uncertainty_calibration | yes | not_testable | share_inside None, n_outside None, n 0 | marginal |
| noise_benchmark | yes | pass | worst_p68_mm_yr 2.298, bins_tested 8, bins_over 0, cells 1396120 | pass |
| pair_share | reported | report_only | share_pairs None, n 0, n_inside 0 | report_only |
| chi_a12_pair | yes | None | difference_mm_yr None, tolerance_mm_yr None, pair  | pass |

**Low-coherence cells (0.4-0.7):** 631025 of 2273479 delivered (0.2776); stated 1-sigma by class {'0.4-0.6': 7.415, '0.6-0.7': 2.743}.

**GNSS step check (reported):** flagged over 1 mm/yr LOS: CADY, EBMD.

**Fake-coherence guard (report only):** 0 of 291461 delivered cells (0.000%) have coherence >= 0.999 and more than 56 jump dates (PROTOCOL-13 A8.4).

Files: `br3_a_grades.json` (this table, with the bins, step check and warnings), `br3_a_points.npz` and `br3_a_meta.json` (export_sf.py), written by the run's chain when grading ended.

**Station GNSS for the compressor (added 2 Dec 2026, report only):** `br3_a_station_gnss.npz`, written by
`export_station_gnss.py`. Each station's step-corrected GNSS LOS series at the radar's dates, with the land piece it
stands on: San Francisco's 6 (TIBB piece 0, the reference's; CADY, CCSF, SBRB, UCSF piece 1; EBMD piece 2), from
the every-cell-counted grading so all six have a series; and Long Beach's 8 (BR2-A, all piece 0), from
`data/insar_lb/br2_a_points.npz`, since the Long Beach project folder is gone.

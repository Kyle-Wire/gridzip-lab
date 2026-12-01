# BR2 Long Beach, run A (insar_pipeline protocol_BR2.yaml)

Public test site: Long Beach, California (Sentinel-1 ascending track 137, IW3, 2021-10-01 to 2025-11-15).
Protocol `review_2026-11-30/protocol_BR2.yaml` (insar_pipeline PR #23), fixed 30 Nov 2026 before any SAR of the site was read, sha256 5685d94b11d7a4f479a9d0a52d82240013e3a3bd7c13d0593f657ec2ddc89136. One look: graded once, no tuning afterwards.

**Restart.** Run A started 2026-11-30T23:29:21Z. WSL was restarted on 1 Dec 2026 at about 01:11 UTC during the SLC download (70 of 148 dates assembled), which killed it. Nothing had been processed or graded. The same run A resumed (2026-12-01T02:16:30Z) from its finished steps. Verified SAFEs were kept and partial assemblies are rebuilt (the pipeline assembles in a hidden partial directory and verifies every burst before a SAFE is moved into slc/). It is still the one look.

**Route verdict:** fail - any graded row FAILS, chi_a12_pair included

**Bridged cells:** 38128

| row | graded | grade | metrics | every cell counted |
|---|---|---|---|---|
| rate_rmse_dd | yes | pass | rmse 1.828, n 28 | pass |
| opera_va1 | yes | pass | n 28, bins_failing 0, pairs_beyond_km 0 | pass |
| rate_bias_loo | yes | pass | abs_bias 0.06, bias 0.06, n 8 | pass |
| uncertainty_calibration | yes | pass | share_inside 1.0, n_outside 0, n 8 | pass |
| noise_benchmark | yes | fail | worst_p68_mm_yr 5.045, bins_tested 8, bins_over 1, cells 1533462 | fail |
| pair_share | reported | report_only | share_pairs 1.0, n 28, n_inside 28 | report_only |
| chi_a12_pair | yes | None |  | None |

OPERA VA1 bins:

| km | pairs | under 5 mm/yr | share | meets |
|---|---|---|---|---|
| 0-10 | 12 | 12 | 1.0 | True |
| 10-50 | 16 | 16 | 1.0 | True |

**Low-coherence cells (0.4-0.7):** 322115 of 2266772 delivered (0.1421); stated 1-sigma by class {'0.4-0.6': 7.108, '0.6-0.7': 4.074}.

**GNSS step check (reported):** flagged over 1 mm/yr LOS: LBC2.

Files: `br2_a_grades.json` (this table, with the bins, step check and warnings), `br2_a_points.npz` and `br2_a_meta.json` (export_lb.py), written by the run's chain when grading ended.

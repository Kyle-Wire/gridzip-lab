# BR4-A1: Seattle / Puget Sound, run A under amendment A1 (the one look)

insar_pipeline protocol `review_2026-12-02/protocol_BR4.yaml` with amendment A1 (commit 5b73bbf, sha256
51f3fe73...; fixed text cc3c88ec... unchanged). Run A resumed from MintPy with no dask cluster
(`exp_br4_seattle_asc137_a_A1.yaml`, sha256 6d66d922...), started by Kyle from the insar app on 8 Dec 2026
19:19:40Z, finished 20:20:44Z (61 min), code `insar_pipeline 2026.10.16 (code 186060f2b335)`. Graded once by the
harness at the end of the run; A12 pair run once afterwards. Nothing was rerun or re-graded.

## Verdict: FAIL (bridge row only)

| row | grade | key metric |
|---|---|---|
| rate_rmse_dd | marginal | RMSE 5.30 mm/yr [1.83, 9.09], 25 within-piece pairs |
| opera_va1 | pass | 0 bins failing |
| bridge | **fail** | piece pair 0/1: 19 of 28 under 5 mm/yr = 0.679 (needs 0.68) |
| rate_bias_loo | pass | -0.72 mm/yr [-3.51, 1.82], n 11 |
| uncertainty_calibration (datum term on) | pass | 11 of 11 inside |
| noise_benchmark | pass | worst p68 3.53 mm/yr, 0 of 8 bins over |

version_1 (protocol as first fixed): same rows, FAIL. Radius readings (report only): 200 m and 300 m both FAIL
(bridge 15 and 13 of 28; rate_rmse_dd 7.98 and 11.52). A12 pair (radar_window, CHI 42a94d34): graded PASS,
difference 1.00 mm/yr against 1.97.

## Files

- `validation.json`, `validation.md`, `noise_benchmark.json`, `noise_benchmark.md`, `*_scatter.png`,
  `series_stations.png`: the harness's own outputs, copied unchanged from `validation/protocol_BR4_BR4-A/`.
- `a12_pair_BR4-A1.json`: `scripts/br1_pair_a12.py --gnss-rate radar_window`.
- `launch_A1.json`: commit, sha256s, config diff, how it was launched.
- `br4_a1_stations.csv`, `br4_a1_points.json`: per station its piece, radar LOS rate at 100 m with its stated
  1-sigma, GNSS LOS rate and sigma; the within-piece double-difference pairs; the bridge row; row metrics at
  100/200/300 m. Per-station radar rates at 200/300 m and per-pair cross-piece residuals are not stored by the
  harness and were not recomputed (one look).
- `br4_a1_bridged_regions.png`: `mintpy/geo/geo_bridged.h5` region layer (0 reference component, 1-13 bridged
  regions by size) with the 11 stations.
- `export_br4.py`: writes the table and the map from the project, read only.

No full points table (the earlier sites' ~48 MB npz) to keep this folder small; it can be made with
`data/insar_sea/export_sea.py` if needed.

## G2 ring check (ground cycle 2, report only)

`g2_ring_check.py` -> `g2_ring_check.json`. Read only on `_kept/br4_seattle_A1`, geo_velocity.h5 (LOS mm/yr, the
run reference), reliable = temporal coherence >= 0.4. Rule fixed before reading (CYCLE2_PLAN G2): "local" if
|disc(<=100 m) - ring(300-1000 m)| > 3 mm/yr.

| station | piece | disc 100 m | n | ring 300-1000 m | n | disc - ring | verdict | bridged |
|---|---|---|---|---|---|---|---|---|
| SEAT | 0 | 2.51 | 168 | 2.01 | 13479 | 0.51 | not local | no |
| SSHO | 0 | 0.70 | 156 | 2.29 | 15192 | -1.59 | not local | no |
| SMAI | 0 | -1.57 | 166 | -0.41 | 14934 | -1.16 | not local | no |
| WAPS | 0 | 0.17 | 170 | -1.59 | 14939 | 1.76 | not local | no |
| CBLV | 0 | 2.52 | 165 | 1.86 | 15159 | 0.66 | not local | no |
| WARM | 0 | 2.97 | 166 | 3.04 | 15181 | -0.07 | not local | no |
| P426 | 1 | -20.82 | 166 | -26.87 | 14672 | 6.05 | local | yes (region 1) |
| WAPO | 1 | 2.28 | 167 | -43.79 | 14554 | 46.07 | local | yes (region 1) |
| UFDA | 1 | -4.85 | 167 | -0.32 | 14971 | -4.53 | local | yes (region 1) |
| KTBW | 1 | -4.84 | 166 | -30.95 | 14467 | 26.11 | local | yes (region 1) |
| ELSR | 1 | 1.96 | 167 | 0.35 | 15091 | 1.62 | not local | yes (region 1) |

ELSR GNSS steps (NGL steps.txt): one in the radar window, 2022-05-13 antenna type changed; the harnesss

## G2 ring check (ground cycle 2, report only)

`g2_ring_check.py` -> `g2_ring_check.json`. Read only on `_kept/br4_seattle_A1`, geo_velocity.h5 (LOS mm/yr, the
run reference), reliable = temporal coherence >= 0.4. Rule fixed before reading (CYCLE2_PLAN G2): "local" if
|disc(<=100 m) - ring(300-1000 m)| > 3 mm/yr.

| station | piece | disc 100 m | n | ring 300-1000 m | n | disc - ring | verdict | bridged |
|---|---|---|---|---|---|---|---|---|
| SEAT | 0 | 2.51 | 168 | 2.01 | 13479 | 0.51 | not local | no |
| SSHO | 0 | 0.70 | 156 | 2.29 | 15192 | -1.59 | not local | no |
| SMAI | 0 | -1.57 | 166 | -0.41 | 14934 | -1.16 | not local | no |
| WAPS | 0 | 0.17 | 170 | -1.59 | 14939 | 1.76 | not local | no |
| CBLV | 0 | 2.52 | 165 | 1.86 | 15159 | 0.66 | not local | no |
| WARM | 0 | 2.97 | 166 | 3.04 | 15181 | -0.07 | not local | no |
| P426 | 1 | -20.82 | 166 | -26.87 | 14672 | 6.05 | local | yes (region 1) |
| WAPO | 1 | 2.28 | 167 | -43.79 | 14554 | 46.07 | local | yes (region 1) |
| UFDA | 1 | -4.85 | 167 | -0.32 | 14971 | -4.53 | local | yes (region 1) |
| KTBW | 1 | -4.84 | 166 | -30.95 | 14467 | 26.11 | local | yes (region 1) |
| ELSR | 1 | 1.96 | 167 | 0.35 | 15091 | 1.62 | not local | yes (region 1) |

ELSR GNSS steps (NGL steps.txt): one in the radar window, 2022-05-13 antenna type changed; the harness's step check
moves its LOS rate by -3.03 mm/yr (E +1.70, N -0.29, U -2.59). P426 has two in the window (2023-09-29 receiver,
2025-08-20 antenna; harness +2.68 mm/yr). No NGL/SOPAC site log is on THE-COW offline.

Caveat: these are geo_velocity.h5 rates (MintPy's whole-series linear fit). The harness's station rates
(validation.json) are fitted on its own per-date readings with an annual term and step offsets, so they differ:
by a near-constant ~4 mm/yr datum on the east side, and by 9-18 mm/yr at P426, UFDA and ELSR.

## Points table for the compressor (G4)

`export_br4_geo.py` -> `br4_a1_points.npz` (31 MB) + `br4_a1_points_meta.json`, from the kept GEO files (the
radar-coordinate files export_sea.py reads were deleted). Same layout and keys as `data/insar_lb/br2_a_points.npz`
for what `physics/ground_triage26.py load_site()` reads, plus `station_piece`. Station series come straight from
the harness's `validation_epochs.csv` (insar_los_mm, gnss_los_mm): nothing reconstructed. The 2 km cells are thinned
to every 2nd geo row and column (709,505 -> 177,360; the geo grid oversamples the radar looks), plus 40,000 random
others. load_site() runs on it, but as written it treats every non-San-Francisco site as one piece and drops bridged
cells, so Kitsap's ring_signed comes out empty: Seattle needs the San Francisco branch (piece from station_piece).

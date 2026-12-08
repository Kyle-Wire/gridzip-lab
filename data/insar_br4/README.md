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

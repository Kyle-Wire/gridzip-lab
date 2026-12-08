# FINDINGS-27: ground cycle 1 held-out look, Seattle / Puget Sound (BR4-A1), 8 Dec 2026

Protocol: insar_pipeline `review_2026-12-02/protocol_BR4.yaml` + amendment A1 (frozen in 5b73bbf before any MintPy output or GPS was read). Code: the cycle 1 candidate (insar_pipeline PR 27, merged as 34ca16a). Outputs: `data/insar_br4/` (6e5a514). One look, graded once; nothing rerun.

## Result: FAIL on record (one row, by one pair)

| Row | Grade | Number |
|---|---|---|
| rate_rmse_dd (within piece) | MARGINAL | 5.30 mm/yr [1.83, 9.09], 25 pairs (pass <= 5) |
| opera_va1 | PASS | 25 pairs, 0 bins failing |
| bridge (across the Sound) | **FAIL** | 19 of 28 under 5 mm/yr = 0.679 vs 0.68 |
| rate_bias_loo | PASS | -0.72 mm/yr, n 11 |
| uncertainty_calibration (datum term on, F4) | PASS | 11 of 11 |
| noise_benchmark | PASS | worst 68th pct 3.53 mm/yr |
| chi_a12_pair (radar window) | PASS | 1.00 vs 1.97 |

As first fixed (version_1): same grades. Report only: coherence floor 0.5 passes every row, 0.7 passes the bridge; radii 200 and 300 m are worse on every station row (F2), so 100 m stays.

## What it says (chart `results/physics/br4_station_offsets.png`)

- The bay rule held where it matters most: the reference piece (six stations east of the Sound) is within +-2.2 mm/yr per station.
- All five Kitsap stations sit in ONE bridged region. A wrong bridge would shift them together; instead they scatter from -10.7 (P426) to +7.4 (ELSR). P426 and WAPO are 4 km apart and differ by 12 mm/yr. So the miss is the Kitsap readings, not the bridge offset.
- Three Kitsap stations (P426, UFDA, KTBW) sit on cells whose own split-half 1-sigma is 17 mm/yr: the product already says those readings are poor (low coherence, forest). ELSR is the odd one: a tight sigma (1.95) and +7.4.
- Per-pair bridge residuals rebuilt from the simple station table give 14 of 28, not the harness's 19: the harness uses double-differenced series over matched dates with step-corrected GNSS. Only the harness number is graded.

## Leads for cycle 2 (phase 0 triage; Seattle is now DEV)

1. Low-coherence bridged readings: grade a station only where its stated sigma allows a test (sandbox: a bridged piece with mixed-quality cells and a known field).
2. ELSR: look for a local cause (site log, GNSS steps; GNSS steps already move P426 +2.7 and ELSR -3.0) before any model change.
3. The flicker-noise GNSS sigma (cycle 1 F3 lead) still stands.
4. Compressor (rule 8): add Seattle's 11 stations to the PROTOCOL-26 pool and rerun `physics/ground_triage26.py` with a stated-sigma term in phase 0.

Ops note: the 4 Dec stop was the flood guard's 16 h pause orphaning dask workers, not memory. Resumed without a dask cluster, the inversion took 25 min.

## Erratum (8 Dec 2026, cycle 2 phase 0, FINDINGS-28)

The first chart and the ELSR lines above used the station table's 100 m geo-velocity rates. Fitted to the harness's own
per-date station readings (what the rows grade), ELSR is +0.9 mm/yr from the east piece, not +7.4, and is not an outlier.
The Kitsap misses are P426 (-11.4) and KTBW (-6.1). The chart was redrawn from the harness readings.

# BR3-A regraded post hoc under the bay rule (report only)

Written 2 Dec 2026, after BR3-A's grades were read. **Not** the grades of record (those stay "no verdict").
It used the same run and protocol_BR3.yaml, with one change: `bridged_grading: components` (insar_pipeline PR 25).
The reference was not moved, because the run is already processed.

| row | grade |
|---|---|
| rate_rmse_dd (within pieces: the 6 city pairs) | pass, RMSE 2.08 mm/yr |
| opera_va1 (within pieces) | pass |
| rate_bias_loo (the city piece, 4 stations) | pass, bias -0.14 mm/yr |
| uncertainty_calibration | **fail**: 2 of 4 inside (CADY -2.66, UCSF +2.12 mm/yr; their limits are 1.82 and 1.77) |
| noise_benchmark | pass |
| bridge (across pieces) | pass: Marin/city 4 of 4, Marin/East Bay 1 of 1, city/East Bay 4 of 4 under 5 mm/yr |

Pieces: 0 Marin (TIBB), 1 the city (CADY, CCSF, SBRB, UCSF), 2 East Bay (EBMD).
The bridges were right. Post hoc, the route would fail on the uncertainty calibration: the stated sigma is too
small at two of the four city stations.

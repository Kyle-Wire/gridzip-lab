# Findings 41: heat cycle 2, fix 3: the slab-lag pair is the biggest gain yet but fails the city count; longwave just misses

Protocol: `physics/PROTOCOL-41.md` (pushed before running). Spent (DEV) data, CPU. HeatSim 0.7.0 frozen; all
candidates are existing off-by-default switches. Driver: `physics/heatc2/p41_fast.py`. Scores: `results/physics/p41_score_*.json`.

## Sandbox (HeatSim `python -m sandbox.run`, commit f3ec0fc): met
Off and all three candidates: 53 passed, 3 failed, 1 not run, 3 no reference; the same cases fail in all four
(D2c, D3b, K2, A2, A3a, A3b listed as not passing in every run). No passing case breaks.

## Fast loop, 7 DEV cities, 563,040 sensor-hours (pass: >= 0.09 °F better, no window > 0.09 °F worse, >= 5 of 7 cities)
| | All hours | Night | Morning | Afternoon | Evening | Cities better | Verdict |
|---|---|---|---|---|---|---|---|
| 0.7.0 | 3.53 °F | 2.95 | 3.85 | 4.21 | 2.94 | - | - |
| F3b ERA5 sky longwave | 3.45 (-0.08) | -0.14 | -0.05 | -0.05 | -0.10 | 7 of 7 | fails by 0.01 °F |
| F3a slab-lag pair (station_delta + street_delta) | 3.16 (-0.37) | -0.04 | -0.73 | -0.62 | +0.05 | 4 of 7 | fails (city count) |
| F3c both | 3.26 (-0.27) | +0.12 | -0.72 | -0.64 | +0.30 | 4 of 7 | fails (night, evening, cities) |

Internal score (Kyle 10 Dec, never published alone), each sensor's fixed offset relative to its network removed, even
days: 0.7.0 3.12 °F, F3b 3.04, F3a 2.73, F3c 2.85. Same ranking.

## Reading
- F3a removes 0.7.0's city-wide cold bias (mean street error -0.5 to -1.3 K in every city becomes -0.6 to +0.3 K) and
  cuts the morning and afternoon error by 0.6-0.7 °F. It makes Amsterdam (+0.26 °F), Basel (+0.47) and Rennes (+0.09)
  worse: the three cities where 0.7.0's bias was smallest (-0.5 to -0.7 K), so the pair overshoots there (Rennes ends
  +0.33 K warm). Same pattern as cycle 1 (pair helps days, single cities break).
- F3b helps every window and every city a little; it misses the pooled line by 0.006 K.
- The two do not add: together nights and evenings get worse (longwave warms the reference column too).

## Next (fix 4, same order)
Compressor on the F3a residuals, split by city, to find what makes the pair overshoot in Amsterdam, Basel and Rennes
(candidates: their ERA5 2 m air already warm at the station, coastal/river setting, plume strength). If it names a
term, sandbox and fast loop it as F3a + that term. F3b stays a positive signal to re-test with a larger set.

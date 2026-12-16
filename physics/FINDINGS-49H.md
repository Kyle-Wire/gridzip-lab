# Findings 49H: sensor settings vs the city spread in night contrast (HeatSim/EXP-2026-008)

Run 16 Dec 2026 in the cloud (CPU, ~10 min, WorldCover read from AWS). Protocol 49H (17c517d) fixed the pass lines
before any cover value was read. Sensor positions: FAIRUrbTemp headers (data/heat_exp008, copied from THE-COW);
anchors: the A14 stations EXP-007 kept. Spent DEV data only: nothing here is a skill score.

| City | sensors | sensor built50 | anchor built50 | dB | sensor tree50 | night contrast obs / model K |
|---|---|---|---|---|---|---|
| Berlin | 11 | 0.26 | 0.29 | -0.03 | 0.64 | -0.38 / +0.75 |
| Birmingham | 23 | 0.54 | 0.45 | +0.08 | 0.30 | -0.09 / +0.73 |
| Turku | 67 | 0.18 | 0.64 | -0.46 | 0.49 | +0.51 / +0.35 |
| Novi Sad | 26 | 0.71 | 0.00 | +0.71 | 0.17 | +2.23 / +1.70 |
| Bern | 55 | 0.55 | 0.30 | +0.25 | 0.30 | +1.36 / +1.37 |
| Biel | 38 | 0.55 | 0.16 | +0.40 | 0.36 | +1.70 / +0.90 |
| Amsterdam* | 23 | 0.61 | 1.00 | -0.39 | 0.20 | +1.69 / +1.12 |
| Ghent | 6 | 0.52 | 0.34 | +0.18 | 0.31 | +1.29 / +1.19 |
| Rennes | 22 | 0.44 | 0.00 | +0.44 | 0.35 | +0.78 / +0.94 |
| Zurich | 276 | 0.53 | 0.22 | +0.31 | 0.37 | +1.39 / +1.44 |
| Basel | 200 | 0.64 | 0.87 | -0.23 | 0.26 | +2.32 / +1.52 |

\* Amsterdam positions are given to 0.01 deg in the source (~1 km).

- **FAIL as registered.** P1: Spearman rho(dB, observed contrast) = 0.26 (permutation p 0.21) < 0.3. P2: bottom 3 for
  sensor built50 are Turku, Berlin, Rennes; Birmingham is not (0.54, mid-pack). Without Amsterdam rho 0.38 (undecided).
  Planted power is low: with a true rho of 0.6, n = 11 recovers rho >= 0.6 only 58 % of the time.
- The anchor half of dB carries nothing (anchor built50 vs observed contrast rho -0.03). Airport anchors read as
  "built" in WorldCover when tarmac is near the mast (Amsterdam Schiphol 1.00, Basel 0.87), which is not a night heat
  source in the same way: the sensor-minus-anchor form was the wrong index.
- **Post hoc, not gated (11 rows):** the sensors' own built50 ranks the observed contrast well (rho 0.83, r 0.76) and
  the model's less steeply: observed +0.43 K per 10 points of built cover, model +0.21 K (half). The residual
  (obs - model) follows sensor built50 (rho 0.58). Tree cover within 50 m runs the other way (rho -0.59).
- Berlin is explained by setting (11 sensors, 64 % tree cover within 50 m, the greenest network). **Birmingham is not**:
  its sensors are as built as Zurich's, yet streets read colder than the anchors at night. That is a city-specific input
  question (sensor siting/height, or anchor choice), not cover.
- Two readings remain for the factor-of-two slope: (R) sub-grid representativeness: the model is read on a 300 m cell
  whose built fraction is lower than the 50 m around sensors placed on streets; (P) the model's night heat island is
  too flat in built cover. EXP-2026-009 separates them (Protocol 50H).

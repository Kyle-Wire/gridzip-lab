# Findings 48H: night anchors and station siting (HeatSim/EXP-2026-007)

Run 12 Dec 2026 on THE-COW (CPU, 4 c3f city runs in 13 min, record closed with exp.py). Protocol 48H (a69c372) fixed
the pass lines first. Spent DEV data only: nothing here is a skill score.

| City | anchors (TPI m) | night bias K (model - obs) | night contrast obs / model K |
|---|---|---|---|
| Berlin 2020 | Tegel -1.7 | +1.13 | -0.38 / +0.75 |
| Birmingham 2020 | Birmingham -0.7, Coleshill 9.1 | +0.82 | -0.09 / +0.73 |
| Turku 2020 | Artukainen -2.9, Turku 2.1 | -0.15 | +0.51 / +0.35 |
| Novi Sad 2015 | Rimski Sancevi 5.5 | -0.35 | +2.23 / +1.70 |
| 7 DEV cities | (c3f) | Bern +0.03, Biel -0.80, Amsterdam -0.55, Ghent -0.15, Rennes +0.06, Zurich +0.07, Basel -0.79 | |

- **P1 FAILS: H-N2 (night contrast too weak everywhere) is falsified as a general cause.** Only Novi Sad is <= -0.30 K;
  Berlin and Birmingham are too WARM at night. Mean night bias over 11 cities -0.07 K.
- **P2 FAILS (as forecast): rule N1** changes anchors only in Bern (Belp) and Zurich (Affoltern); night RMSE +0.025 and
  +0.016 K. Not adopted. H-N1 (hollow anchors) has no support.
- **Post hoc, not gated (11 cities, one row each):** the modelled night street-minus-anchor contrast tracks the observed
  one (r 0.77) but with slope 0.36: the model compresses city-to-city differences (too little where observed contrast is
  2+ K, too much where streets read colder than the station, as in Berlin and Birmingham). Two readings, not yet
  separated: (a) the networks' sensors sit in different settings (green or courtyard sites read cool) = inputs/
  representativeness; (b) the model's night heat island does not scale enough with built form. Inputs first: check
  where the Berlin and Birmingham sensors sit before any physics.

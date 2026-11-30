# Findings 20: literature failure modes against our wind, ground and fire errors (30 Nov 2026)

Protocol: `physics/PROTOCOL-20.md` (committed before any search). Brief with sources and charts: project files
`model-research/WIND-FIRE-GROUND-RESEARCH.md` (library, 03-Science-and-Methods).

## Part W (wind): W1 match
`physics/research_wind.py` -> `results/physics/research_wind.json`. 545 points (C 120, T21 105, E 320).
Synthetic: 10 of 10 noise seeds (2000-2009) named no wall-side word.
- Winner: `side_wall` (+1.37) + `e^(−wall_cells/4.12)·side_wall` (−0.29) + `e^(−wall_cells/5.39)·lp` (+0.24).
- `side_wall` pays: inclusion 1.00, bootstrap 0.83, all three folds transfer, null p 0.05, coefficient > 0 as the
  protocol predicted -> **W1 match**. `wall_cells` pays again (inclusion 1.00, bootstrap 0.93). `lee_wall` (bootstrap 0.23)
  and `front_wall` (0) do not.
- Descriptive: near-wall points (< 4 cells) by dominant side read ln error −0.45 (side, n 52), −0.51 (lee, 27; ×0.62 on
  the stricter side split of the chart, n 18), −0.44 (front, 25); points ≥ 4 cells away +0.19 (n 461). Near-wall counts here
  include ties and differ from FINDINGS-18's 84; T21 near −0.45 (31), E near −0.38 (53).
- Reading in words: a near-wall velocity deficit on every side, as Han, Ooka & Kikumoto (2020) report for coarse
  bounce-back; given that deficit and the contrast, points beside flow-parallel walls are relatively less slow.
  Lead (not a test): the existing WindSim wall model on T21 / Case E near-wall points, beside step 12's grid test.

## Part G (ground): station-side (descriptive)
`physics/research_ground.py` -> `results/physics/research_ground.json`. Pawnee V2-fix, 5 GNSS stations, 10 pairs.
- No term: rms 3.48 mm/yr. Station offsets (4 free): 0.23 (99.6 %). OK05+OK07 group (picked from GNSS rates alone):
  0.76 (95 %), leave-one-out 0.82, offset 4.39 mm/yr. Distance (|e| on km): 4 %, slope −0.10 mm/yr per km.
- G2: station-side. G3 (post hoc, OPERA VA1 threshold, not a regrade): 4/10 within 2 mm/yr, 9/10 within 5; 68th
  percentile |e| 4.49 mm/yr.
- Change after the protocol (disclosed): the protocol's `distance` model on signed errors is meaningless because pair
  order is arbitrary; it was replaced by |e| against distance before the reading was taken.

## Part F (fire): terms only
`physlib/fire_research.py` (8 terms). No search: the blind fires are scored first.

## New reusable terms
`physlib.terms.WIND_WALL` (DOMAINS "wind_wall"), `physlib.insar.INSAR_GNSS` (DOMAINS "ground_pairs"),
`physlib.fire_research.FIRE_RESEARCH`.

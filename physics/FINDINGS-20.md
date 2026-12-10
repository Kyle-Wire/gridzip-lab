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
# Findings 20: the LBM's contrast error sits next to walls (30 Nov 2026)

Protocol: `physics/PROTOCOL-20.md` (committed before the search, 38ae775). Code `physics/contrast_fields.py`, figure
`physics/figures/contrast/contrast_by_wall.png`, results `results/physics/contrast_fields.json`. 545 points: AIJ C
(120), Tominaga 2021 1H (105) and AIJ Case E blind (320, four directions).

**Synthetic check: passed.** Pure noise named no geometry term in 10 of 10 seeds (1800 to 1809).

**Reading: named, `wall_cells`.** The winner is
`ln(model/measured) ≈ 0.097 − 0.087 / wall_cells + 0.237 · e^(−wall_cells / 4.1) · ln(model / site median)`.
`wall_cells` has inclusion 1.00, bootstrap 90 %, transfers on all three leave-one-site-out folds, and null p 0.05.
No other geometry word pays (`d_up` bootstrap 43 %, `gap_cells` 43 %, `open_up` 17 %, `h_up` 3 %, inclusion ≤ 0.01).

In words: the model's contrast error (fast places too fast, slow places too slow) is strongest at points within a few
grid cells of a building wall, and fades with about a 4-cell scale away from it.
- Within 4 cells of a wall (84 points, T21 and E): the error grows as speed^0.56.
- 4 or more cells away (461 points): speed^0.21.
- By site, near / far: Case E 0.65 / 0.19, T21 0.34 / 0.22. Case C has no point within 4 cells, and its far slope is
  0.37, so C's contrast is **not** explained by this word.

Against the contrast-only search (the grammar offered only `lp` and the offsets), the geometry winner codes the
held-out site better on all three folds (bits per reading: leave out C 6.51 vs 6.56, T 7.30 vs 7.50, E 6.88 vs 7.01).

**Second reading (the lp coefficient).** The protocol compares the plain `contrast` term's coefficient with and
without geometry. Both winners use grammar shapes of `lp` instead of the plain term, so both coefficients are 0, and
the JSON's "explained" flag (true) is vacuous; it is not used. Read descriptively instead (the implied slope of the
fitted model on lp by wall distance, in the JSON): with geometry, the slope 8 or more cells from a wall drops from
0.22 to 0.10, and near walls it stays 0.5 to 0.7. So the word localises the contrast; it does not remove it.

**What it means (as fixed in the protocol).** A resolution error: the flow within a few cells of a wall is
under-resolved at the run grids (16 cells per block; 0.95 m at Case E), with no wall model. The next WindSim test is a
grid test with its prediction fixed before it runs: on a finer grid, points that move beyond 4 cells from a wall
should lose most of their contrast. Never a correction factor.

**Limits.** The terms were chosen after seeing the contrast, so this names a word; it is not a test. Only 84 points
are near walls, and none are from Case C. Case E's averaging is unconverged (p95 0.11 to 0.14), so part of the
near-wall scatter may be noise. The earlier wall-model runs (WindSim F3 step 4 on C, step 9 D9-W) did not help, but C
has no near-wall points, so they did not test this.

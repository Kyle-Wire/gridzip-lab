# Findings 18W: the LBM's contrast error sits next to walls (30 Nov 2026)

Protocol: `physics/PROTOCOL-18W.md` (committed before the search as PROTOCOL-18.md, 38ae775; renamed because the flood protocol 18 took that name on main). Code `physics/contrast_fields.py`, figure
`physics/figures/contrast/contrast_by_wall.png` (`physics/figures18w.py`), results `results/physics/contrast_fields.json` (since rewritten by protocol 20, which extends this search; this file keeps the 18W numbers). 545 points: AIJ C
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

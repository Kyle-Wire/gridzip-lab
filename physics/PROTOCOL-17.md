# Protocol 17: the LBM's along-wind street error, AIJ Case C and a held-out copy (written 29 Nov 2026, before any search below)

**Why.** WindSim F3 step 10 scored the LBM once on Tominaga and Shirzadi (2021), and it failed. That layout is a 3 × 3
cube array with streets one block wide, which is AIJ Case C's 1D layout at half scale. In 1H the level is right (×0.99),
but the pattern is wrong: the street running with the wind reads 30 to 60 % too fast, and the cross streets beside the
blocks read slow. Case C reads ×1.25 high at D/16. Kyle's standing rule: put the domain's formulas into the compressor
and run it against the model's errors.

**Seen before this was written:**
- step 10's hit rates and levels, and its point map (`WindSim docs/validation/f3_step10/result/pedestrian_ratio.png`);
- Case C step 6 R0's level and hit rate (FINDINGS-13/14).

So this protocol can only name words for a pattern already seen. It is not a test.

**Data.** Target y = ln(model / measured) per point, on grid 0.01. Coordinates are in block widths b (C: D = 0.2 m;
T21: H = 0.1 m), centred on the middle block.
- **C:** WindSim F3 step 6 R0, Case C 1D at D/16 (`results/physics/f3s6_R0_points.csv`). Scalar speed at z = 0.1 b,
  with mirror pairs averaged.
- **T1:** step 10 1H (`t21_1H_points.csv`). 2D mean speed at z = 0.1 b, on y ≥ 0.
- **T3:** step 10 3H (`t21_3H_points.csv`), the same with a 3 b centre tower.

C measures scalar speed and T measures the 2D mean vector, so a dataset offset `src` is always offered.

**Terms (geometry only, fixed now).** The streets lie between blocks at 0, ±2 b with half-width 0.5 b.
- `along`: δ [|y| in the along-wind street, 0.5-1.5 b, outside the intersections].
- `cross`: δ [|x| in a cross street, 0.5-1.5 b, outside the intersections].
- `inter`: δ [in both, an intersection].
- `fetch`: x + 2.5, the distance from the array's front face, in b.
- `wall`: the distance to the nearest block face, in b.
- `lp`: ln(model speed / U_ref), the contrast word from T.WIND.
- `src`: δ [T21], the instrument and dataset offset.

**Searches and rules (fixed now).**
- **S1 (C + T1 pooled, the same layout).** `LF.search` with `T.WIND` and these terms, grammar on, as in protocols 9,
  14 and 16.
  - Folds: C → T1 and T1 → C (the cross-dataset pair), and upstream → downstream and back (x < 0, x ≥ 0).
  - A term **pays** with inclusion ≥ 0.8, a per-input bootstrap ≥ 60 %, transfer on both cross-dataset folds, and
    null p ≤ 0.05.
  - Before S1, a synthetic check: pure noise at y's sd must name no geometry term in ≥ 9 of 10 seeds (seeds 1700 to
    1709). Otherwise S1 is reported as "untrustworthy".
- **S2 (T3 alone, descriptive).** The same search on T3, folded upstream and downstream only. Does the S1 word recur
  when a tower stands in the middle?
- Each reading is reported as named, not named or untrustworthy.

**What a named word would mean, fixed now.** If `along` (or a grammar shape of it) pays, the LBM over-channels the
street that runs with the wind. The candidate physics is too little turbulent exchange between the street and the flow
above it, letting momentum run down the open street. That would be tested next in WindSim with its own protocol, for
example on the SGS model or the wall treatment, never by a correction factor.

**Limits.** Fewer than 200 points over two instruments, and the terms were chosen after seeing the map. One run per
dataset.

Outputs:
- code: `physics/street_fields.py`;
- figure: `physics/figures/street/`;
- results: `results/physics/street_fields.json`;
- write-up: `physics/FINDINGS-17.md`.

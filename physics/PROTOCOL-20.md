# Protocol 20: what drives the LBM's contrast error across three sites (AIJ C, Tominaga 2021, AIJ Case E) (written 30 Nov 2026, before any search below)

**Why.** WindSim F3 step 11 scored AIJ Case E (Niigata) blind with the LBM, and it failed: 50.0 % pooled against 66 %.
Its level is close (×1.09), but FINDINGS-17's contrast error is back and stronger (β 0.47; C 0.37, T21 1H 0.37):
the model's fastest quarter of points reads ×1.32 and its slowest ×0.80. Step 11 phase A showed that a larger
Smagorinsky constant makes β larger, so subgrid mixing is not the cause. Kyle's standing rule: put the domain's
formulas into the compressor and run it against the model's errors.

**Seen before this was written:** the per-direction and pooled scores of Case E (WindSim docs/validation.md, step 11
phase B), its scatter plot, and the quartile levels above. No geometry term below has been computed on any point.

**Data.** Target y = ln(model / measured) per point, on grid 0.01. All runs at Cs 0.12, L 0.5, walls off, one seed.
- **C:** WindSim F3 step 6 R0, Case C 1D at D/16, 120 points at z = 0.1 D (scalar speed).
- **T:** F3 step 10 1H at H/16, 105 pedestrian points at z = 0.1 H (2D mean speed).
- **E:** F3 step 11 phase B, Case E at 0.95 m full scale, N, E, S, W, 320 points at 2 m full scale (scalar speed).

**Terms (geometry only, fixed now).** Each is computed from the run's own solid map in the flow frame (wind along +x),
as a 2D map of column top heights on the run grid. H_loc is the site's low-rise height: C 0.2 m, T 0.1 m, E 5.7 m / 250.
- `d_up`: distance upwind (along −x) to the first solid column, over H_loc, capped at 10.
- `h_up`: the tallest column within 3 H_loc upwind, over H_loc (shelter).
- `open_up`: the open fraction of the upwind ray over 5 H_loc (exposure).
- `gap_cells`: the open width across the flow (along y) through the point, in grid cells, capped at 40 (how well the
  passage is resolved).
- `wall_cells`: horizontal distance to the nearest solid column, in grid cells, capped at 20 (how well the near-wall
  flow is resolved).
- Offered with them: `lp` = ln(model / site median model), the contrast word in T.WIND, and dataset offsets
  `src_T`, `src_E` (not geometry words).

**Search and rule (fixed now).**
- `LF.search` with `T.WIND` and these terms, grammar on, the same guards as protocols 9, 14, 16 and 17.
- Folds: leave one site out, in both directions of use: (C+T) → E, (C+E) → T, (T+E) → C.
- A geometry term **pays** with inclusion ≥ 0.8, a per-input bootstrap ≥ 60 %, transfer on all three leave-one-site-out
  folds and null p ≤ 0.05.
- Synthetic check first: pure noise at y's sd must name no geometry term in ≥ 9 of 10 seeds (1800 to 1809). If that
  fails, the reading is "untrustworthy".
- **Second reading, fixed now:** the contrast word's coefficient with and without the geometry terms offered. If a
  paying geometry term cuts the `lp` coefficient by half or more, the contrast is "explained by" that term.

**What a named word would mean, fixed now.**
- `gap_cells` or `wall_cells`: a resolution error. Narrow passages and the near-wall layer are under-resolved at
  16 cells per block, so a finer grid or a wall model is the next WindSim test.
- `d_up`, `h_up` or `open_up`: a wake error. Wakes recover too slowly (sheltered too slow) and exposed points are over
  sped. The candidate is the inflow turbulence or the averaging, tested next in WindSim with its own protocol.
- Nothing named: the contrast is not tied to these geometry words, and the next step is a WindSim run with longer
  averaging (8 flow-throughs or more) to separate scatter from bias.
- Never a correction factor.

**Limits.** 545 points over three instruments and sites, dominated by E (320). The terms were chosen after seeing the
contrast, so this can only name a word for it, not test it. One run per dataset and direction, and Case E's averaging
is unconverged (p95 0.11 to 0.14).

Outputs:
- code: `physics/contrast_fields.py`;
- figure: `physics/figures/contrast/`;
- results: `results/physics/contrast_fields.json`;
- write-up: `physics/FINDINGS-20.md`.

*Renumbered 30 Nov 2026 (bookkeeping only, nothing re-run): written and committed as Protocol 18 (38ae775), but main
had meanwhile taken 18 and 19 for the FloodSim edge work, so this protocol and its findings are now 20. Text, terms
and results are unchanged.*

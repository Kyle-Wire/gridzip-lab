# Protocol 20: do other modellers' known LBM/LES failure modes match our street-wind error? (written 30 Nov 2026, before any search below)

**Why.** Kyle's standing approach (30 Nov 2026): when a model fails, first research whether others hit the same
problem and how they solved it, then add those domain terms to the compressor and check whether the errors match.
The research brief is `docs/library` / project files `model-research/WIND-FIRE-GROUND-RESEARCH.md` (30 Nov).

**Seen before this was written:** FINDINGS-18 (the contrast error sits within ~4 cells of walls, β 0.56 near vs 0.21
far; Case C not covered), and the research. No term below has been computed on any point.

## Part W: wind (LBM street speeds, the Protocol 18 data)

**What the literature says the pattern should look like.**
- Han, Ooka & Kikumoto (2020, arXiv:2009.04352): on coarse grids, plain bounce-back "prevents the LBM from capturing
  the accurate shear drag on the wall"; their fix is a wall-function bounce (Spalding's law). A missing wall drag makes
  flow running *along* a wall too fast.
- SimScale's AIJ Case D validation (LBM, k-ω SST DDES): "an overprediction in wind velocity in the leading probes" and
  "an underprediction in the rearmost (leeward) probes", main deviations in the wake of a windward building.
- Blocken (2018, Build. Simul. 11:821), citing Yoshie et al. (2007): open-flow speeds within ~10 %, sheltered wake
  speeds under-predicted, attributed to too little turbulent kinetic energy (too little mixing into the wake).

So the near-wall error should split by **which side of the wall** the point is on: too fast beside walls the flow runs
along (side walls), too slow behind walls (lee / wake). A uniform near-wall resolution word (`wall_cells`) cannot
tell those apart.

**Terms (fixed now).** From the same column-top maps as Protocol 18 (flow frame, wind along +x), n = unit vector from the
point to its nearest solid cell (from the distance transform's nearest-index), w = e^(−wall_cells / 4):
- `side_wall` = w · |n_y|: the nearest wall runs along the flow (wall-shear deficit). Prediction: coefficient > 0.
- `lee_wall` = w · max(0, −n_x): the nearest wall is upwind of the point (the point is in its lee). Prediction: < 0.
- `front_wall` = w · max(0, n_x): the nearest wall is downwind (windward face, stagnation). No prediction.
Offered alongside Protocol 18's library (T.WIND + GEO + SRC, including `wall_cells`).

**Search and rule.** As Protocol 18 exactly: `LF.search`, leave-one-site-out folds (C, T, E), 10 noise seeds
(2000–2009) that must name no wall-side term in ≥ 9 of 10, and a term "pays" with inclusion ≥ 0.8, bootstrap ≥ 0.6,
all folds transfer and null p ≤ 0.05.

**Readings.**
- W1 **match**: `side_wall` pays with coefficient > 0, or `lee_wall` pays with coefficient < 0 (the literature's
  wall-shear / wake pattern is in our error). Then the lead for WindSim is a wall-function bounce at walls (Han et al.),
  not only finer grids.
- W2 **no match**: neither pays with the predicted sign; `wall_cells` alone stays the description, and the step 12 grid
  test stands as the test.
- Descriptive (no rule): mean ln(model/measured) within 4 cells of a wall by side (side / lee / front), with counts.

**Limits fixed now.** Words picked after FINDINGS-18; only 84 points within 4 cells; Case C has none. This names a
pattern; it is not a test. The step 12 grid runs (in progress on THE-COW) are the test.

## Part G: ground (InSAR method 2, Pawnee station pairs)

**Literature.** OPERA DISP-S1 VA1 (Staniewicz et al. 2025/26, arXiv:2511.12051 v2, Sec. V): "unique station pairs within
50 km", GPS and InSAR LOS velocity double differences, binned about every 5 km; a frame meets the requirement "if
approximately 68% of the residual values ... fall below 5 mm/yr"; GNSS series are "corrected for step anomalies such as
those associated with antenna changes". Monument problems (NETP, A6) show station-side errors are real.

**Seen before this part was written (disclosed):** a first look at the pair table and a free per-station offset fit
(station offsets left 0.22 of 3.08 mm/yr rms; an OK05+OK07 group left 0.75). So Part G is descriptive only, not a test.

**Data.** `data/insar_m2/fix_rerun/v2_fix_points.npz` station series (radar 200 m mean, GNSS LOS), shared dates, rate from
[1, t, sin 2πt, cos 2πt].

**Terms.** Per pair error e_ab = (radar_a − radar_b) − (gnss_a − gnss_b):
- `station_offset` (one per station, sum zero): e_ab = s_a − s_b. A station-side error.
- `gnss_group` (one coefficient): the two stations whose GNSS rate stands apart from the rest by the most (picked from
  the GNSS rates alone, not from the errors) against the others.
- `distance` (one coefficient): e ∝ pair distance (a radar-side spatial error, troposphere or ramp).

**Readings (descriptive; Pawnee is spent, nothing is regraded).**
- G1: rms of pair errors explained by each term, and the leave-one-pair-out error.
- G2: "station-side" if `station_offset` or `gnss_group` explains ≥ 70 % of the error variance and `distance` < 20 %.
- G3: the share of pairs within 5 mm/yr (OPERA's VA1 threshold), reported beside our 2 mm/yr rule, labelled post hoc.

## Part F: fire (terms only, no run)

Fire's blind score lands tonight; no search runs on fire data until it is scored, so nothing here touches the blind
fires. Terms are added to `physlib/fire.py` for the next search after the blind score; see that file.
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

# Protocol 18: does the downstream edge explain round 1's depth misses? (FloodSim, CHI flood wall check)

*Written 30 Nov 2026, before the inputs below exist. Seen before writing:*
- *round 1's scores for San Lorenzo, Meramec and Little Sioux (CHI `FLOOD-WALLS-RESULTS.md`);*
- *their box-edge charts.*

*Not yet computed: rule E's edge levels (CHI `FLOOD-WALLS-2-PLAN.md`) and the per-mark terms. Post hoc on spent data, so a lead, not a test.*

**Why.** Kyle's standing rule (24 Nov 2026): when a model fails, teach the compressor the domain's formulas and run it
against the model. Round 1 failed rule D. The plan's reading is that every town missed in the direction its
downstream edge pushed it. Round 2 bets on that reading, so check it first with the edge's own physics.

**The term (new, physlib `flood_depth` family): `edge_shift`.**
- Formula: err = b · Δe · exp(−x_e / (λ · L_b)).
- Δe is the round-1 run's peak level at its downstream edge (median along the outfall side, from `box-edges.json`) minus rule E's level for that town. It is computed without the marks.
- x_e is the mark's distance from the downstream edge, along the box (`d_edge`).
- L_b = h/S comes from rule E's output.
- λ is searched over 0.05 to 2, the same family as `edge_drawdown`.

**Offered with it:** the round-1 FLOOD_WALL terms (`edge_loss`, `channel_distance`, `volume_scale`, ...), and a free offset per town.

**Fixed now:**
- **Edge reading confirmed** if `edge_shift` is in the winner with 0.5 ≤ b ≤ 1.5, it saves bits over the per-town offsets alone, and the null search (19 shuffles of Δe across towns) gives p ≤ 0.05.
- **Edge reading rejected** if `edge_shift` is not picked, or b < 0.25.
- **Anything else:** no finding.

With three towns this has little power. A null does not stop round 2; a rejection is reported to the flood thread
before its tuning runs.

**Inputs (CHI, pushed by THE-COW):**
- `runs-summary/walls/<town>-terms.csv`
- `docs/validation/walls-test/<town>.json`
- `runs-summary/walls/test/<town>/box-edges.json`
- `docs/validation/walls-2/edge-<town>.json`

**Script:** `physics/flood_walls_round1.py`.

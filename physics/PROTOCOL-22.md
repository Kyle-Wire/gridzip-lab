# Protocol 22: what carries E4's misses? (post hoc, spent data, a lead only)

*Written 1 Dec 2026, after E4's result was read (CHI `FLOOD-WALLS-4-RESULTS.md`: rule M median miss 1.43 m on 39
pairs). Protocol 19 stays as written. It needs NHDPlus and NWIS covariates that only THE-COW can fetch, and it runs
there. This protocol uses only fields already in `walls-4/e4-pairs.json`. Its answer is a lead for a rule built and
tested on new pairs, never a verdict on these 40.*

**Data.** r = rule M's level minus the upper gauge's peak, one per computed pair. Pairs with |r| > 5 m are gross
faults, such as a wrong main stem (MI 04150800, +156 m), or a reach so steep or long that 1D fails outright. They are
listed apart and left out of the search, since the 1 cm grid spans ±5 m.

**Terms** (`FLOOD_REACH`, new in `physlib/terms.py`):
- `section_overreach`: 1 if the sections hit the 4.8 km cap;
- `overtopped_share`: glass sections over all sections;
- `critical_share`: critical sections over all sections, with sections = reach length / 200 m;
- `reach_length`: ln(1 + L/Lb), with Lb = 0.7 · bankfull depth / S;
- `small_river`: ln Q.

The grammar is on and the search is robust, as in protocols 17 and 18.

**Guards.** Folds east and west of 95° W. Bootstrap B = 200 by pair. Null: 19 shuffles. A term is a lead if it is in
the winner with inclusion ≥ 0.8 and null p ≤ 0.05.

**Script:** `physics/flood_e4_posthoc.py <CHI checkout>` → `results/physics/flood_e4_posthoc.json`.

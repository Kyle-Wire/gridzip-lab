# Protocol 25: audit terms for flood, fire and wind (independent model audit, 5 Dec 2026)

*Written 5 Dec 2026 before the step 1 run. Audit thread "Audit flood, fire and wind models".*

**Why.** An independent audit of FloodSim, FireSim and WindSim (project files `model-audit/`) named the most likely
missing physics in each model from the record and the literature. The fix pipeline asks for compressor domain terms
before sandbox and real tests, so later threads can look for each one in real errors.

**Terms** (`physlib/audit_terms.py`): flood `bridge_afflux`, `deck_contact`, `backwater_bed`, `jarrett_n`,
`storage_deficit`, `narrow_wall`; fire `cure_deficit`, `irrigated_evt`, `green_share`, `low_growth_run`,
`night_vpd_below`, `ign_burnable_250`; wind `force_moment`, `bb_deficit`, `sgs_wall`, `avg_noise`. Formulas and
sources are in the file.

**Step 1 (synthetic, this PR).** `python -m physics.audit25`: n 240 in 12 groups, plausible input ranges, library =
the domain's audit terms + two decoys (group offsets, a noise column). Plant one term at 1 sd of the noise.
Pass: every planted term is the first winner in >= 4 of 5 seeds, and with nothing planted no physics term is named
in >= 4 of 5 seeds per domain.

**Step 2 (later threads, not run here).** Use the terms on real errors only under that model's own protocol:
- flood: add `bridge_afflux`, `deck_contact`, `jarrett_n`, `storage_deficit` to Protocol 24's term set for the
  RT-3 verdict (needs per-site fields: bridge distance and velocity, soffit, reach slope, Q at the read time).
  No RT-3 level was read for this protocol.
- fire: add `cure_deficit` / `irrigated_evt` / `green_share` and `low_growth_run` / `night_vpd_below` to the A45/A46
  cell tables (needs pre-fire NDVI or LANDFIRE EVT class per cell, hourly HRRR VPD).
- wind: `force_moment` on near-ground points needs the local tau per point (a stats field WindSim does not save yet).

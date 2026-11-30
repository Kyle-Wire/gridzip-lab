# Protocol 19: what carries the error left in rule M's gauge check? (FloodSim, CHI flood wall check round 4)

*Written 30 Nov 2026, before E4 has been run. No E4 residual exists. Seen before writing: the edge research
(`/mnt/project-files/flood-research/FLOOD-EDGE-RESEARCH.md`), round 2's three E0 gauge misses (−1.30, −0.49, −3.37 m),
and gridzip-lab PR 27's `FLOOD_EDGE` terms. Protocol 18 is withdrawn: its input, rule E's edge level, failed its own
gauge check, so there is no edge to test against.*

**Why.** Kyle's standing rule (24 Nov 2026): teach the compressor the domain's formulas and run it against the model.
CHI's round 4 (`FLOOD-WALLS-4-PLAN.md`, E4) predicts 40 upper-gauge peaks from the gauge below. Whatever error remains
belongs to the reach, and 40 pairs give the compressor real power to say which part.

**Data.** The residual is r = rule M's level minus the upper gauge's recorded level (m), one per computed pair, from
CHI `docs/validation/walls-4/e4-pairs.json`. The fallback and rule E residuals are a second and third run of the same
search, reported beside M's.

**Terms offered** (PR 27's `FLOOD_EDGE`, plus a free constant). Each is computed from inputs only:
- `conveyance_deficit`: A_bf / A_visible at the upper gauge (from E4's carve);
- `confluence_share`: NHDPlus drainage area joining between the gauges over the upper gauge's;
- `rating_extrapolation`: the upper peak flow over the largest flow USGS measured there (NWIS field measurements);
- `vertical_datum`: 1 where either gauge is NGVD29;
- `edge_reach`: exp(−km_apart / Lb), Lb = h/S from E4;
- `downstream_control` with x_c the distance from the upper gauge to the nearest NHDPlus confluence below it.
`loop_rating` and `tide_phase` are left out (peak-file data has no hydrograph; no pair is tidal). `edge_backwater` is
left out (rule M starts from a measured level).

**Fixed now:**
- The search is `LF.search` with these terms, grammar on, as in protocols 9, 14, 16 and 17, residuals coded at 1 cm.
  The folds are east and west of 95° W (pairs split by the upper gauge's longitude).
- A term **carries the error** with inclusion ≥ 0.8, a per-pair bootstrap ≥ 60 %, transfer on both folds, and null
  p ≤ 0.05 (19 shuffles of that term's values across pairs).
- Before the search, a synthetic check: pure noise at the residuals' sd must name no term in ≥ 9 of 10 seeds (seeds
  1900 to 1909). Otherwise the search is reported as "untrustworthy".
- If E4 passes and no term carries the error: reported as "no structure left", which supports rule M as it is.
- If a term carries the error: it is a lead for a rule M revision, on new pairs only (plan A1 item 6 forbids reusing
  these 40).

**Script:** `physics/flood_e4.py`, written before E4's residuals are read. It takes `e4-pairs.json` and the covariates
file written by CHI's E4 tool's companion (`walls-4/e4-covariates.json`, inputs only).

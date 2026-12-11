# Protocol 36: sea-level terms on FloodSim's sea-level misses

*10 Dec 2026.* (Numbered 36 to leave room: the other flood-type threads are adding protocols the same day.)
Why: project rule 8. FloodSim's sea-level fast loop 1 (FloodSim `benchmarks/slr/FASTLOOP.md`, 10 practice tide gauges)
checks whether measured sea-level rise acts the way FloodSim's scenarios assume. Before any fix, the compressor is
asked what the misses follow.

## Terms (`physlib/sealevel_terms.py`, `FLOOD_SEALEVEL`, 10 terms)
nodal_cycle, depth_gain, estuary_depth_gain, secular_range, estuary_secular, sea_year, seasonal_swing (range case);
range_growth, big_shift, rare_floor (flood-day case). Sources are in the module docstring.

## Cases (`physics/sealevel/p36_compressor.py`, input `results/physics/sealevel_dev_score.json`, a copy of FloodSim's score)
- **range**: one reading per gauge-year, (MHHW − MSL) minus the gauge's base-window mean, metres. Zero if the tide rides
  on the mean sea unchanged.
- **days**: one reading per gauge-year of the latest window, log((measured flood days + 0.5) / (predicted + 0.5)), the
  prediction being the base window's daily highs lifted to that year's own mean sea level.

## Rule (fixed before the run)
A term is reported as named only if the winning formula saves more bits than every one of 19 shuffled searches
(shuffled within gauge; p ≤ 0.05) and holds its sign with each gauge left out. Otherwise it is a lead or nothing.
A random decoy column is in every search. Tool check: `--planted` adds a known nodal swing and a known range-growth
effect, which must both be named.

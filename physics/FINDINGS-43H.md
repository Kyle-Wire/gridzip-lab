# Findings 43H: heat cycle 3, cold nights (fast loop, DEV only)

_Renumbered 42H/43H at merge (11 Dec 2026): the compound-flood and sea-level threads also took 42 and 43. Script and result file names (p42_*, p43_*) are unchanged._

Protocol: PROTOCOL-43H.md (pass rule fixed before scoring). Baseline k050 = half-strength slab-lag pair (passed the
Sydney TEST-H1 exam), 7-city DEV raw street RMSE 1.790 K (3.22 °F). All runs on top of it. HeatSim branch
claude/project-thread-wigu4k 7eed18e. Chart: project files heat-error-research/charts/12-cycle3-night.png.

| Label | Switch | Pooled change K (°F) | Windows N/M/A/E (K) | Cities better | Verdict |
|---|---|---|---|---|---|
| c3b | HEATSIM_LONGWAVE=forcing | +0.010 (+0.02) | -0.01/+0.02/+0.01/+0.02 | 5/7 | fail |
| c3c | HEATSIM_STATION_NODE=mo | -0.001 (-0.00) | +0.02/-0.03/-0.01/+0.01 | 2/7 | fail |
| c3a | HEATSIM_BG_HEIGHT=blending | not run | - | - | dropped (same class as c3d; its sandbox ran > 90 min) |
| c3d | HEATSIM_TAU_BG_H=6 (new) | +0.025 (+0.05) | +0.04/0.00/+0.01/+0.07 | 0/7 | fail |
| c3e | HEATSIM_GTOP_SCALE=0.5 (new, built cells) | -0.023 (-0.04) | -0.16/-0.02/+0.10/-0.06 | 4/7 | fail (afternoons) |
| **c3f** | **HEATSIM_GTOP_SCALE_NIGHT=0.4** (new) | **-0.058 (-0.10)** | **-0.18/-0.01/-0.00/-0.08** | **6/7** | **PASS** |

c3f: 3.22 -> 3.12 °F; internal (offsets removed, even days) -0.097 K. Window bias (K) night -0.81 -> -0.22,
evening -0.68 -> -0.31, morning/afternoon unchanged. Zurich +0.021 K (worse), the other six better.

Lessons:
1. Anything that warms or cools the air ABOVE the city (slab memory, slab background height, station node) cancels
   through the station anchor: night bias stayed -0.8 K under c3b-c3d. The anchored contrast is
   street air - [k slab + (1-k) node] (k = pair weight), so only physics that moves street air relative to the slab moves it.
2. Weakening the canyon-top exchange (street air vs slab) is the lever: c3e halved the night bias but over-warmed
   afternoons; restricting it to the dark (faded out by 200 W/m2 of sun) keeps the night gain and loses nothing by day.
   Physical reading: buoyant daytime venting vs a weak night shear layer over skimming flow (Harman et al. 2004).
3. Sandbox: the new knobs add no new sandbox failure. K2 (cycle 1 plume ordering, col 4 0.649 K vs col 8 0.663 K)
   fails in every run since 10 Dec including the baseline: pre-existing, to be looked at separately. D3b at
   TAU_BG 6 h: 5.6 % vs 5 % (flagged marginal beforehand).
Strength check (c3g, 0.25): pooled -0.041 K (night -0.13, evening -0.05), 6/7 cities, but WORSE than 0.4 (night bias
overshoots to +0.18 K; Zurich +0.08). The compressor thread forecast a flat curve (best 0.35, no gain over 0.4); the
real curve turns up faster below 0.4. 0.4 is kept; no further sweep. Next: an intermediate exam on a fresh held-out
street set (TEST-H1 is spent; TEST-H2 is open-site airports only, so it cannot test a street-air change).

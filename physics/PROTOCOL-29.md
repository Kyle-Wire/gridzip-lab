# Protocol 29: flood cycle 2 triage (8 Dec 2026)

Post hoc, spent DEV data only (the 23 FloodSim RT-3 intermediate sites, configuration A = no carve). Leads, not results.
Input: FloodSim `benchmarks/cycles/c2/triage/c2-sites.json` (from `features.mjs`: RT-3 result files, BED-3 at the
gauge's Q2, NBI-1 bridge table). Script: `physics/flood_triage_c2.py`; terms `FLOOD_C2B` (new: `bed_deficit`,
`flight_depth`, `flight_share`) with `FLOOD_RT2`, `FLOOD_C2` and `FLOOD_C1` picks. Chart `physics/figures/p29_triage.png`.

## Result
- `bed_deficit` (model's lowest bed at the gauge − lowest measured stage) wins: sd 0.75 → 0.63 m, 0.074 bits per
  reading, null p 0.02, sign 5/5 state folds, inclusion 0.57 (under the 0.8 lead line). Spearman with error 0.74 (p 5e-5).
- Without the measured terms (what an ungauged build can use), nothing beats the null at n = 23. Spearman: flight-day
  depth 0.42 (p 0.05), bridge 0.52 (p 0.01), bankfull depth 0.31, area 0.29, slope −0.16.
- Reading: the bed at the gauge is too high where the model reads high, and bridge sites carry most of the larger
  deficits. FloodSim cycle 2 G1 (flight-day hidden channel) and G2 (scour below bridges) test it (FASTLOOP.md there).

# Protocol 43: tune the measured-sea anchor, then ask the compressor what is left (10 Dec 2026)

Written before any number below was computed. Numbered 43 to stay clear of sibling threads' protocols (FloodSim
`benchmarks/slr/FASTLOOP.md` amendment A3 calls it "Protocol 37"; that number was taken). Follows `physics/BO-LOOP.md`.

**Model under test.** FloodSim `slrMeasured` (off by default): today's sea = the gauge's mean over the last N years
(N = 5 as built), carried forward on NOAA's Intermediate scenario curve.

**Data.** NOAA CO-OPS monthly mean sea level (public domain) at the 10 DEV gauges of the FloodSim sea-level fast loop,
exported by `node benchmarks/slr/score.mjs dev` (`hind` and `annual` per station). DEV only: the 12 TEST gauges are not
read here.

**Score (H).** Per gauge and origin year E = 2005 … 2020: forecast of the mean sea of E+1 … E+5 = anchor(N, ending E)
+ c · (curve(E + 3) − curve(anchor middle)). H = median over gauges of each gauge's median |miss|, m.

**Step 1, Bayesian optimization** (`physlib.bo_loop.tune`, 12 runs, first run = the built setting N = 5, c = 1):
N in 1 … 15 (rounded), c in 0 … 2.
**Adopt rules:** N changes only if H falls ≥ 0.003 m against (5, 1) and N is off its bounds; c ≠ 1 becomes a switch
only if it lowers H a further ≥ 0.005 m against the best N at c = 1. Otherwise the pin stays N = 5, c = 1.

**Step 2, compressor at the best setting** (`physlib.sealevel_terms.FLOOD_SEALEVEL_FORECAST`, 6 terms + a decoy):
residual = measured − forecast, grid 0.001 m, gauges as hold-out folds and as null blocks (N = 19 shuffles).
**A term counts as missing physics only if it is selected, the null gives p ≤ 0.05 and it transfers across gauges.**
Then it becomes an off-by-default switch for the next round. Origins overlap, so readings within a gauge are not
independent; that is why folds and nulls are whole gauges.

**Tool check (planted).** Add 0.5 × anom to the residual: `anchor_high` must be named.

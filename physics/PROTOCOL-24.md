# Protocol 24: what carries FloodSim 2D's misses at the RT-2 gauges?

*Written 3 Dec 2026, about 15:00 UTC, before any RT-2 level was built, run or read.*

**Why.** FloodSim RT-2 (`benchmarks/rating/rt2/REGISTRATION.md`, FloodSim PR 39) puts FloodSim 2D at 40 randomly
drawn USGS gauges at high flow, under CHI round 4's pass rule. This protocol does two things:
- whatever the verdict, it asks which inputs carry each site's error;
- if RT-2 fails, the answer picks the next registered try (configuration B, or a roughness or structure change).

It is a lead, never a verdict on the RT-2 sites.

**Data.** r = each scored site's error (`rt2/verdict.json`, `sites[].error`: model minus measured, mean over the
direct measurements at or above Q2/2). Fields per site come from its `rt1.json`:
- `slope`;
- `bankfull.D`;
- `lidarNearGauge`, less the lowest measured level (`ghRange[0]`): this is `hidden_m`;
- the top step's flow;
- `q2Cfs` × 0.0283.

`rt2/sites.json` gives a bridge within 100 m of the gauge.

**Terms** (`physlib/terms.py` `FLOOD_RT2`): `hidden_bed`, `steep_roughness`, `overbank`, `bridge_at_gauge`,
`bankfull_depth`.

**Predicted before reading** (sign, then size):

| Term | Sign | Why |
|---|---|---|
| `hidden_bed` | + | the model has less conveyance than the river, so it reads high; about 0.2 to 0.5 m per m hidden |
| `steep_roughness` | − | rough steep streams run deeper than the default table lets them |
| `overbank` | + or − | which way the floodplain roughness table is wrong is not known; reported |
| `bridge_at_gauge` | + | piers and abutments narrow the real section, so the measured level is higher, which reads as the model low. Not known; reported |
| `bankfull_depth` | + | as `hidden_bed`, weaker |

**Guards.** With 40 or fewer sites:
- folds leave out one fifth of the states at a time (5 folds, states shuffled with seed 24);
- bootstrap B = 200 by site;
- null: 19 shuffles of r.

A term is a **lead** if all of these hold:
- it is in the winner with inclusion ≥ 0.8;
- null p ≤ 0.05;
- its sign agrees in at least 4 of 5 folds.

**What follows.**
- `hidden_bed` or `bankfull_depth` as a lead points to configuration B on new sites, sized by BED-1
  (`benchmarks/rating/bed/PROTOCOL.md`).
- `steep_roughness` or `overbank` goes to a roughness sandbox case first.
- `bridge_at_gauge` goes to a bridge sandbox case.
- A null means the misses are not in these terms, and the next step is the research loop again.

**Script:** `physics/flood_rt2_p24.py`, written after RT-2's sites are drawn and before its verdict is read.

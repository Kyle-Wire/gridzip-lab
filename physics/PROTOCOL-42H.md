# Protocol 42H: heat cycle 2, fix 4: why the slab-lag pair overshoots in Amsterdam, Basel and Rennes

_Renumbered 42H/43H at merge (11 Dec 2026): the compound-flood and sea-level threads also took 42 and 43. Script and result file names (p42_*, p43_*) are unchanged._

Written 10 December 2026 (about 15:40 UTC), before any search below. Spent (DEV) data, CPU, HeatSim 0.7.0 frozen.

## Research
Protocol 41: the pair (station_delta + street_delta) takes 3.53 -> 3.16 °F pooled on 7 DEV cities and removes 0.7.0's
city-wide cold bias, but overshoots warm where 0.7.0's bias was smallest (Amsterdam, Basel, Rennes). Heat cycle 1 saw
the same pattern (pair helps days, single cities break). The pair is all-or-nothing: street air minus the reference
column's slab departure, station value = ERA5 2 m air plus the plume.

## Compressor
Rows: city-hours (network-mean street error, model - obs, with station level, as Protocol 38) of the F3a run, 7 cities.
Terms: HEAT_C1 + HEAT_C2 plus three new pair terms (physlib HEAT_PAIR, committed with this code):
- `pair_shift`: b . (street air with the pair - street air without it), network mean per hour: the pair's own
  correction. b > 0 means the correction is too strong; b < 0 too weak.
- `pair_shift_day`, `pair_shift_night`: the same split by sun up / sun down.
Folds: each city left out; clustered null by city (19 shuffles). A term is a lead if named, transfers in >= 5 of 7,
clustered p <= 0.05.

## If `pair_shift` (or a split) is named: a strength knob
HeatSim switch `HEATSIM_PAIR_WEIGHT` (k): the subtraction in street_delta and the plume-only station value are blended
k . pair + (1 - k) . 0.7.0. k = 1 must be bit-identical to the F3a pair and k = 0 to 0.7.0 (sandbox checks both, plus
the full sandbox at the chosen k). Then BO over k in [0, 1] on the 7 DEV cities (4 tries; k = 0.5 first) with the P41
pass rule (>= 0.05 K better pooled, no window worse by > 0.05 K, >= 5 of 7 cities better than 0.7.0).
If nothing is named, report and stop; no knob is built.

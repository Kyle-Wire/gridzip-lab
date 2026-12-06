# Findings 26: HeatSim cycle 1 triage (protocol 26)

6 December 2026. Protocol `PROTOCOL-26.md` (written before the search). Script `physics/heatc1/p26_triage.py`, terms
`physlib.terms.HEAT_C1` (domain `heat_c1`), numbers `results/physics/p26_heat_cycle1.json`. Spent data only (DEV).
HeatSim 0.7.0 unchanged; candidates built from this are in HeatSim branch `claude/project-thread-c8eyhs`
(`validation/prereg/2026-12-06_cycle1.md`).

## R1: network-mean street error per city-hour (13 networks, 17,568 city-hours, each network's mean removed)

- Winner: operator + sun + sun_lag + shallow_bl + qf_shape; error sd 1.04 -> 0.94 K. Transfers to 9 of 13 left-out
  networks (fails Amsterdam, Basel, Novi Sad, Turku), so it is NAMED under the protocol's rule (>= 9 of 13).
- The operator coefficient is -0.25, not near -1: the rule "operator confirmed as the main daytime cause"
  (-1.3 to -0.7 and sd -25 %) is NOT met. The daytime cold is carried by `sun` (-0.0016 K per W/m2, about -1.4 K at
  900 W/m2), which is collinear with the operator term by day. So on day-to-day data the compressor cannot tell
  "station stand-in warms with sun" from "street sensors warm with sun" (radiation error or real sunlit-street heat).
  The hour-of-day means and the no-city runs (HeatSim cycle 1 record) are what single out the stand-in.
- `qf_shape` +0.38 (anthropogenic heat's afternoon-peaked shape reads too warm by afternoon relative to night) and
  `shallow_bl` -0.15 (streets too cold under shallow night layers) are small.

## R2: station stand-in minus ISD per city-hour

- Winner: sun + sun_lag + shallow_bl + clear_night + diurnal_shape; sd 1.31 -> 1.13 K; transfers to 13 of 13.
- Physics named: the node warms with sunlight (+0.8 K at 900 W/m2), is warmer under shallow night layers (+0.75 K at
  h = 100 m) and colder on clear nights (-0.7 K). This is the grass skin counted on top of 2 m air (day) and the slab's
  heat held in a shallow layer (night), matching the no-city runs.

## What it feeds

HeatSim cycle 1 candidates C1 (station value from ERA5 2 m plus the city's slab excess) and C2 (street read-out without
the reference slab's lag). Neither leans on the compressor's coefficients. Expectation vs outcome: operator was expected
to win R1 alone by day; it shares the day with sun and its rule was not met. Timing and evening_storage were expected in
the evening and did not enter (the timing term is weak once readings are re-centred).

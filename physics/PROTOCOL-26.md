# Protocol 26: HeatSim cycle 1 triage (phase 0 of pipeline v1.0)

Written 6 December 2026, before the compressor search below was run. HeatSim is frozen at 0.7.0; nothing here changes
the shipped model. All data named here is SPENT (DEV bucket): the 12 FAIRUrbTemp networks and New York 2018-19 used by
every HeatSim re-score, their ISD stations, and the ERA5 forcing cached on THE-COW. CPU only.

## Already seen before this protocol was written (exploration, same spent data)

Using HeatSim's own 0.7.0 re-score runs (`phys_all_passing`, unanchored point runs) with the level set the way
`validation/hybrid/abs_eval.py` sets it (hourly median of station minus open-site node):
- the street sensors' sub-hourly readings were averaged to the hour by FLOOR (HH:00-HH:59 labelled HH), so each
  hourly value stands ~25 min after its label; re-centring the window cuts the apparent model lag by ~0.3 h and the
  hourly error by up to 0.2 K (Birmingham 1.04 -> 0.89 K);
- the open-site node (HeatSim's stand-in for an official station) reads 0.9-1.5 K warmer than ERA5's own 2 m air at
  the ISD stations (afternoon peak +1.7 K), while ERA5 itself is within -0.3 K of the stations at every hour;
- with the level taken from that node, street air is 1.4 K too cold by day and about right at night;
- the unanchored street air runs warm in the evening (+1.2 K at 18-19 h) and cold in the morning (-1.1 K at 8 h).
- `street_residuals.csv` (protocol 21) holds UNANCHORED street air in `model_C`; fine for protocol 21's departures,
  not for level or timing.

## Readings

R1 (level and timing). y = network-mean error (model street, level as above, minus observed street, centred obs; New
York compared at the half hour) per city-hour, 13 networks x 1104 or 2592 hours. Folds: leave one network out.
R2 (station stand-in). y = open-site node minus ISD median per city-hour (same folds).

## Terms (physlib domain `heat_c1`, constants free)

| term | form | what a win means |
|---|---|---|
| operator | b . (T_open - T_ERA5) at the stations | the level carries the station stand-in's own error into the streets |
| sun | b . S | daytime heating too weak or strong |
| sun_lag | b . dS/dt | sunlight timing (ERA5 hour-ending convention) |
| sensor_rad | b . S / sqrt(U) | passive-shield radiation error on street sensors (or real sunlit-street heat) |
| timing | b . dT_obs/dt | model cycle late or early (storage, labels) |
| evening_storage | b . [sun down] . exp(-t_since_sunset / 3 h) | canyon heat released too slowly / too much after sunset |
| shallow_bl | b . [sun down] / h_BL | night layer too shallow or deep for the released heat |
| calm | b . 1/U | ventilation |
| clear_night | b . [sun down] . (1 - cloud) | longwave cooling |
| qf_shape | b . (q_f shape - 1) | anthropogenic heat timing |
| diurnal_shape | a sin + b cos (2 pi h / 24) | shape with no physics name (control) |

## Rules (fixed now)

- A term is named only if it saves bits on the full set AND transfers (saves bits) on at least 9 of 13 left-out networks.
- "operator" is CONFIRMED as the main daytime cause if it wins R1 with coefficient between -1.3 and -0.7 and the R1
  error sd drops by at least 25 % with it.
- Expectation written now: operator wins R1 by day; timing and evening_storage share the evening; R2 is named by sun
  (the node heats with sunlight), not by U.
- Every result goes to FINDINGS-26.md, nulls included. Findings feed HeatSim cycle 1 candidates; they are not a test.

# Protocol 41: heat cycle 2, fix 3: the station node's morning timing (slab lag) and sky longwave

Written 10 December 2026 (about 14:35 UTC), before any run below. Spent (DEV) data, CPU. HeatSim 0.7.0 frozen; every
candidate is an existing off-by-default switch (off = bit-identical).

## Research (opened)
- Protocol 38: the grass-skin switch trades nights (0.09 °F better) for mornings (0.08 °F worse); the compressor names
  the station level (`operator`) first on 7 DEV cities.
- Heat cycle 1 (6 Dec): the slab lags ERA5 2 m air (+1 to +3 K evening, -1 to -2 K morning). `station_delta` (C1) and
  `street_delta` (C2) remove that lag from the station value and the streets; on Berlin/Zurich/NYC they cut day RMSE
  2.3 -> 1.8 K only as a pair (each alone broke nights). Cycle 1 said: register them as one paired fix.
- HeatSim swing study 5 diagnosis (24 Nov, 13 street networks, spent): ERA5 downward longwave alone
  (`HEATSIM_LONGWAVE=forcing`) lowered the error in every window (night 1.467 -> 1.431, morning 1.830 -> 1.797,
  afternoon 1.771 -> 1.729, evening 1.538 -> 1.500 K, mean |error|). Protocol 31 found ERA5 longwave ~30 W/m2 below
  HeatSim's formula at these places.

## Candidates
- F3a: `HEATSIM_STATION_DELTA=1 HEATSIM_STREET_DELTA=1` (the cycle 1 pair).
- F3b: `HEATSIM_LONGWAVE=forcing`.
- F3c: F3a + F3b.

## Sandbox first (HeatSim `python -m sandbox.run`)
Rule: every case that passes with the switches off passes with the candidate's switches (as swing study 5). A candidate
that breaks a passing case does not go to real data.

## Fast loop (7 DEV cities as Protocol 38: Bern 2019, Biel 2023, Amsterdam 2018, Ghent 2019, Rennes 2018, Zurich 2020,
Basel 2022), picked because the morning miss and the station-level term show up there. Off reference = Protocol 38 BO
run 00 (0.7.0). One-line pass rule (as P38): pooled street-air RMSE falls by >= 0.05 K AND no window (night, morning,
afternoon, evening) worse by > 0.05 K AND at least 5 of 7 cities better. The morning window is reported first.
Scores are given raw and, for the fast loop only (Kyle, 10 Dec: internal only, show both), with each sensor's fixed
day/night offset removed (learned on odd days, scored on even days). The pass rule is judged on the raw score.
A passing candidate then goes to the compressor (what is left) and to an intermediate exam only if it clearly wins.

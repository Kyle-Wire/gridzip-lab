# Findings 39: heat cycle 2, fix 1 (sensor-sun correction in scoring): FAILS; the spread is mostly fixed per-sensor offsets

Protocol: `physics/PROTOCOL-39.md` (pushed before running; amendment A1 dated). Spent (DEV) data, CPU, HeatSim 0.7.0
unchanged. Order followed: research (Nakamura & Mahrt shield formula; P38), compressor (P38 names `sensor_rad`),
sandbox, then the fast loop on real networks, NYC (mount metadata) and the two sunniest networks first.

## Sandbox: passes (after a bug it caught)
Synthetic 60-sensor network on Bern 2019 forcing, shield error up to 7.3 °F (4.1 K) in calm sun plus real lagged shade.
First run moved the network mean by 0.06 K (rule < 0.01 K): the code subtracted (c - median c), not the hourly network
mean of the correction. Fixed (A1). Then: 98 % of the planted shield error removed, all planted real shade kept, network
mean unchanged; shade-only case loses nothing. `results/physics/p39_sandbox*.json`.

## Fast loop: fails
| Rule | Result |
|---|---|
| Even-day sensor spread down >= 20 % in >= 9 of 13 networks | 0 of 13; cuts 0-11 % (sun hours 0-17 %) |
| NYC tree-vs-pole sun-gain gap shrinks >= 70 % both years | 62 % (2018), 51 % (2019) |
| City-hour mean moves < 0.05 K | 0.00 K (holds by construction) |
Targeted networks: NYC 2018/2019 spread cut 7 % / 6 %; Novi Sad (sunniest) 0 % (too few sensor-days for a fit); Basel 4 %.
**Dropped.** Logged in the CHI test ledger (heat/p39-shield-sandbox pass, heat/p39-shield-fastloop fail).

## Why: a correction to how Protocols 31 and 38 were read (diagnostic, after the fail)
`p39_split.py` splits the per-sensor fit (odd days fit, even days scored):
- sun term alone (shield formula X): 2-18 % of spread (median ~6 %); plain sun S: 3-22 %.
- each sensor's fixed day and night offset alone: 15-34 % (median ~25 %).
- both together: 20-42 %.
Protocol 31's "sun gain explains 44 % of sensor spread" fit included those per-sensor offsets. Most of what it found is
a fixed offset per sensor, not a sun response. Protocol 38's verdict (the sun part is instant, so sensor error) stands,
but the sun part is small. Wind in the formula did not help (X does slightly worse than plain S): ERA5 10 m wind is
not the wind at the sensor.

## What the offsets could be, and next (cycle 2, fix 2)
A fixed warm or cool offset per sensor, day and night, is either siting HeatSim's 2 m street layer and place term miss
(trees, paving, water, building height around the sensor) or sensor calibration/mounting. Next by the same order:
research what sets per-sensor offsets in street networks; compressor on the per-sensor day and night offsets against
site features from HeatSim's own layers (canopy, impervious, building height, distance to water, sky view); sandbox;
then the fast loop on networks with the widest offsets (Zurich, Turku, Basel). If site features explain them, that is a
model fix (place term); if not, it is calibration and belongs in scoring.

Chart: `physics/figures/p39/07-offset-vs-sun.png`.

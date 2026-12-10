# Protocol 32: tidal (sunny-day) flooding terms

*10 Dec 2026.* Why: FloodSim's tide edge has never been compared with a measured street depth (flood coverage audit,
9 Dec). Project rule 8 asks for the compressor's domain terms before hand tuning. The tidal fast loop is FloodSim
`benchmarks/tidal/FASTLOOP.md` (amendment A1).

**Terms:** `physlib/tidal_terms.py`, `FLOOD_TIDAL`, 12 terms: onset offset, bay amplification, surge share, short high
water, wind set-up, carry-over, poor low water, spring tide, seasonal level, drift, rain before, phase lag.
Residual r = measured minus model depth (m) at a street sensor on one high tide.

**Step 1, synthetic:** `python -m physics.tidal32 plant`. Pass rule, written in the script before it ran: each planted
term is the first winner in at least 4 of 5 seeds, and with nothing planted no physics term is named in at least 4 of 5.
**Result:** PASS, 13 of 13 rows at 5 of 5 (`results/physics/tidal32_plant.json`).

**Step 2, real data, no flood model:** `python -m physics.tidal32 real rows.csv`. The "model" is the still-water line:
depth = NOAA gauge high water minus the sensor's own fitted onset level (FloodSim `benchmarks/tidal/triage/onset.csv`).
Rows: 14 tide-driven FloodNet NYC sensors, every dry-weather high tide from 0.10 m under the onset upward, 2021 to
Nov 2026, TEST and SEALED episode days left out; a zero on a tide 0.15 m or more over the onset is taken as a sensor
outage and dropped. n = 3,029. Groups and folds = sensors (leave one out). 20 shuffles for the null.

**Result (`results/physics/tidal32_real.json`):** the still-water line already misses by a median of 0.3 in. The
winner is onset_offset + bay_amplification + wind_setup: 0.21 bits saved per reading (null max 0.15, p = 0.048);
wind set-up alone gives 0.16. Coefficients: onset +0.014 m (the accuracy-fitted onsets sit about half an inch high),
rise 0.92 m per m above the onset (look-alike: short_high_water, not separable), wind −0.00027 and −0.00030 m per
(m/s)² for the east and north components of the wind's "from" direction at Sandy Hook: a southwest wind raises the
street water against the gauge line, a northeaster lowers it, about 1.5 in at 22 mph. The formula transfers to 11 of
14 left-out sensors (not City Island, which uses the Kings Point gauge, Beach 84 St or Davenport Ct 1).
Inclusion: wind_setup 1.00, phase_lag 1.00, spring_tide 0.65.

**Reading:** once the onset level is right, sunny-day depth is still water to within an inch, and the one piece of
physics a single edge level cannot carry is wind set-up inside the bay, worth one to two inches. It is small beside
the onset level itself, which the data cannot test: that needs lidar ground and the model (the fast loop).

**Step 3 (not run):** the same library on FloodSim's misses at the fast-loop boxes, with the model's ground at each
sensor, once runs exist.

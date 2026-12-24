# Findings 56: the compressor on today's misses, three fixes, and a fair test of topology (24 Dec 2026)

Protocol: `physics/PROTOCOL-56.md` (A1-A3 written before each scored run). Practice (DEV) data only, CPU only.
Scripts `physics/sweep56/`, results `results/physics/sweep56/`, pictures and the Madison tables in project files
`compressor-56/` (the Madison tables hold values derived from CC BY 4.0 readings and stay out of git, as in HeatSim).
The compressor points at leads; none of this proves a fix.

## 1. Madison 2016 street poles (HeatSim EXP-164, 116 poles, 7 tiles)

Model = HeatSim local physics (EXP-164 off runs); measured = UW-Madison WSC loggers (Schatz and Kucharik, EDI
knb-lter-ntl.324.26, CC BY 4.0). Per-pole anomalies about each 10 km tile. Inputs made here from ESA WorldCover 2021,
USGS 3DEP 1/3" and lake outlines; nothing fitted to temperature.

**Size.** Night: model differences 0.50x measured (order r 0.66); one scale alone removes only 5 % of the squared miss, so
the night miss is mostly a wrong pattern, not only a wrong size. Afternoon: 2.03x (r 0.49); one scale removes 76 %.

**Which surface is the wrong size** (`size.response_ratio`, 300 m shares, built + tree + water held together, lawn and
field the baseline; ratio = model effect / measured effect, 90 % with small-group widening):

| | night | afternoon |
|---|---|---|
| built-up | 0.50 (0.40-0.65) too weak | 1.32 (1.08-1.81) too strong |
| trees | -0.23 (-0.68-0.00): measured +0.25 F warmer than lawn per step, model ~0 | -3.9 (-8.9 to -2.2) WRONG SIGN: measured +0.15 F, model -0.59 F |
| lakes | 0.11 (-0.01-0.24): measured +0.63 F per step, model +0.07 | measured ~0: no ratio |

In words: at night open lawns and fields cool far more than HeatSim says, and the air near the lakes stays far warmer
than it says; poles among trees stay warmer than poles on open grass, which HeatSim does not show. In the afternoon
HeatSim makes tree-covered spots cooler than lawns, but the loggers read them no cooler (slightly warmer).
Predictions (section 4): built 0.3-0.7 at night RIGHT (0.50); lakes below 0 at night WRONG (0.11, interval touches 0);
trees > 3 by day WRONG IN FORM (the size is not too big, the sign is wrong); built 1.5-3 by day WRONG (1.32).

**Gate on the shape miss** (model x best scale minus measured; tiles as groups, 4 km blocks as a check, both agree):
night leads water within 1-3 km (rho -0.68, fam p 0.001; forecast gain 0.053 K of 0.28, 19 %, range -0.00..0.14) and
grass within 1 km (rho +0.56, gain 0.041 K, 15 %); `causal.graph` keeps both as direct; terrain position (cold-air
pooling) is NOT named (rho -0.2, p > 0.4). After those two terms nothing is left in space (neighbour p 0.29, hot-spot
scan p 0.12, topology p 0.93; prediction "no blob after the named terms" RIGHT).
Afternoon raw miss: trees within 100 m (rho -0.73, gain 0.17 K of 0.43, 39 %) and built (0.12 K, 28 %); after built and
trees, the shape miss still has spatial structure (neighbour p 0.001) and follows ground height: direct term elevation
(rho +0.50), 0.072 K per 10 m, the standard lapse rate is 0.065. HeatSim brings reanalysis points to the domain centre's
height (`inputs.py` LAPSE_RATE) but has no height correction cell by cell; the poles span 257-343 m. A plain lapse
correction lowers the typical afternoon shape miss 0.192 -> 0.169 K and the night raw miss 0.320 -> 0.273 K (not fitted;
stand-in only, the engine was not rerun).

**Leads sent to the heat thread, as tests:** (1) night: open-grass radiative cooling and lake warmth within 1-3 km are
~0.1-0.3x their measured size (same water-place effect as NYC EXP-151, now in a second city); (2) afternoon: tree
cooling has the wrong sign against lawns (fix tree air coupling before any size change); (3) height: possible only (see the correction below).

## 2. Wildfire size, house floods, ice

- FireSim EXP-106 (78 practice fires, 16 states; ln of model area at 48 h over real final area, median +1.48 = 4.4x too
  big): no lead. Only outcome-built columns (days detected, detections) line up, i.e. the fires the model overruns are the
  short-lived ones, which is "the model has no stop" again. Planted power 0.67. Nothing new for the fire thread.
- FloodSim EXP-526 (Ida marks, NYC): only 6 sites keep every input (2 dropped for a missing ground check; W2 now says
  so). Within a site the mark miss follows the ground error (rho +0.71, p 0.012) but buys less than the bar; planted
  power 0.25: the table is too small to name anything between sites.
- Ice (EXP-820..825): no per-night residual rows are committed anywhere; asked the winter thread for one.

## 3. Weak points fixed (each with planted and empty data)

- W1 `scan.screen` on pre-demeaned residuals: between level now skipped. Planted rho 0.3 on 7 tiles: found 70 % -> 81 %;
  noise: 3.5 % -> 2.0 % false.
- W2 `residuals.load` says how many rows and whole groups a missing input drops (`t.dropped`, warning, in the gate).
- W3 `physlib/size.py`: size versus shape. First planted run: planted wrong-size inputs found 100 %, but right inputs'
  intervals held 1 only 77-87 % (rule 85 %): FAIL; A2 small-group widening; re-run on new seeds: 88-92 % on 30 groups,
  88-92 % on 7 groups, planted still 100 %: PASS. Collinear share sets (built+tree+grass+water sum to ~1) now warn.
- `physlib/after_test.py`: one command that runs size, response ratios, the gate on miss and shape miss, and the space
  checks on any residual table.

## 4. Topology (Kyle's question)

`physlib/topo.py` (persistent blobs on a nearest-neighbour graph; A3 changed the statistic to a threshold-free cluster
score after the first form could not see a spot holding its group's peak). Scored run, 200 seeds per pattern,
detection rate:

| | noise | one hot patch | hot + cold patch | gradient | ring |
|---|---|---|---|---|---|
| topology | 6.0 % | 11.5 % | 33.5 % | 16 % | 9.5 % |
| hot-spot scan (plain) | 4.0 % | 23.5 % | **79.5 %** | 32 % | 7 % |
| neighbour check (existing) | 6.5 % | 9 % | 16 % | 90 % | **90 %** |
| position screen (existing) | 2.5 % | 3 % | 22 % | **100 %** | 2 % |
| any-shape position screen (existing) | 6.5 % | 13.5 % | 24 % | 99.5 % | 32.5 % |

Rule: keep topology only if it beats every existing check by 20 points on a patch or ring pattern. It does not (best
margin +9.5 on hot + cold): **topology is not kept.** The plain hot-spot scan clears the same bar (+55 points on hot +
cold, false 4 %) and joins `after_test`. None of the checks sees a single broad patch well at this size; that needs more
points per place, not another statistic.

## 5. The habit

After every scored test, the model's thread runs `python -m physlib.after_test <its residual table>` and pastes the
summary lines plus the leads into its result note; leads go back as tests. Proposed as a change request (rules frozen
to 15 Jan 2027), not adopted here.

## Correction (24 Dec 2026 ~21:10Z, after the coordinator's check)
The height slope is 7.2 K/km (3.9 F per 1,000 ft), near the standard 6.5 K/km; the first chat message misstated it in
F per 10 ft and was corrected. Pole ground spans 257-343 m (within-tile SD 16 m). Tile bootstrap with small-group
widening, afternoon shape miss: elevation alone 7.1 K/km (4.2-11.0); with built/tree 100 m 7.2 (4.0-8.0); adding lake
distance and water within 3 km 5.4 (0.2-7.8); adding built 300 m and 1 km 5.3 (-0.3-8.0). The height term is tangled
with lake distance and paved share and cannot be separated on 7 tiles: lead 3 is downgraded to "possible", to be judged
in a second city.

## Round 2 (24 Dec 2026 ~21:30Z, coordinator's list: campus wind, wildfire stops, river sites)
`after_test` bug found on the river table and fixed: the shape table compared raw levels with demeaned values (test added).
- **Campus wind, WindSim EXP-063 (15 points, one case): too small for any group test.** Descriptive only: the
  scored read (speed of the mean vector at 3 m) misses by median |ln| 0.94 (model too calm, bias +0.94); the scalar
  mean-speed read the run also wrote misses by 0.44 (bias +0.19), and the 5 m read by 0.57. Calm spots (point 2:
  model 0.004 vs 0.11) are where the vector read collapses. A question for the wind thread, not a lead: is the
  measured value like-for-like with the vector read at those spots?
- **Wildfire stops, FireSim EXP-106 (40 fires that really stopped within a day, 13 states):** the model still grows
  them 1.7x from day 1 to day 2. No input names who grows most (weather, humidity-proof share, rain, size, season);
  planted power 0.42: **too small** to call this a null.
- **River peaks, FloodSim EXP-158/160 (138 peaks, 6 creeks):** within a creek the model's peak level rises only 0.69x
  as much as the measured one as flow rises (90 % 0.58-0.87; per creek 0.54, 0.59, 0.66, 0.73, 1.2; Stony's 8 peaks have
  no measured slope). So the model is too high on ordinary peaks and closer on the biggest ones (e.g. 01464500 +0.40 m
  median, +0.15 m on its top 3 flows). The gate on the miss names flow (rho -0.50, fam p 0.002) but the forecast gain in
  median miss is ~0 because the constant offset dominates; the point is the shape: a constant range offset (D103 A2,
  b = +0.41 m) over-corrects the largest floods. Lead for the river owner: check the stage response to flow (channel
  width / floodplain roughness at high flow) and whether the range offset should depend on flow. Planted power 0.92 on
  the miss, 0.58 on the shape miss.
- **Winter ice nights (CHI PR 311 tables, 1,129 wet nights, 19 spent practice stations, two arms):** whole-table gate
  names nothing (planted power 1.00). Size 0.75x (product) / 0.82x (LC-k); cloud, sky long-wave and air effects
  0.67-0.88x measured (too flat). Misses at "likely": 13 (7 stations) / 8 (5); at both levels 2 / 0 — too few to gate.
  Missed refreezes lean to cloudier nights at every station with a miss (+0.65 / +0.86 SD sky long-wave) vs +0.17 for
  a station-held-out linear reference: weak lead. False warnings lean to clear nights, but the reference does too
  (-0.51 vs -0.65): borderline-night effect, not a fault. Note: conditioning residuals on obs to "hold" it is invalid
  (any model that uses an input then shows a slope on it); the reference-model comparison is the fair null.

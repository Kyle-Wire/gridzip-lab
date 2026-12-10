# Protocol FIRE-1: scoring wildfire models at the house, real fires (written 23 Nov 2026, before any data was opened)

Ask (Kyle, 23 Nov 2026): research wildfire models, test them with the compressor, and build a frontier property-level
model for the house report. He agreed the scope the same day: run anywhere in the US, prove on fires that reached
homes, report (1) chance and direction of fire reaching the block, (2) ember exposure at the house, (3) flame length
and heat at the walls, (4) what the owner can change; route B (fast spread + ember and house ignition first, then
GPU fire physics coupled to WindSim with house-to-house spread).

**Seen before this was written:** catalogue pages for CAL FIRE DINS, WFIGS perimeters, LANDFIRE FBFM40, NIST Camp
Fire observations and USFS Wildfire Risk to Communities (what each holds and its licence line); the ELMFIRE software
page (EPL-2.0); the abstract of Qin 2025 (UMD); Szasdi-Bardales et al. 2025 (IJWF WF24027: WRF-Fire into SWUIFT on
the Marshall Fire; ignited structures −13 % in the best case, Jaccard 0.42-0.51, Sørensen 0.59-0.67); the abstract of
Young et al. 2025 (Fire Technology 61:7). No perimeter, damage point, fuel raster or model output has been opened,
plotted or scored. A download of the data listed below was started on Kyle's PC with the instruction to run no
analysis of outcomes.

## 1. Fires and the split (fixed now)

| set | fire | year | state | why |
|---|---|---|---|---|
| calibration | Camp | 2018 | CA | ember-driven, NIST timed observations |
| calibration | Tubbs | 2017 | CA | wind-driven run into a city grid |
| calibration | Marshall | 2021 | CO | grass fire into suburbs; the published score to beat |
| calibration | East Troublesome | 2020 | CO | timber crown run, sparse homes |
| blind | Almeda | 2020 | OR | urban corridor, house-to-house |
| blind | Lahaina | 2023 | HI | grass into a dense town, outside the West's fuels |
| blind | Eaton | 2025 | CA | ember storm into a street grid |
| blind | Palisades | 2025 | CA | chaparral into hillside homes |
| blind | Chimney Tops 2 | 2016 | TN | Southeast hardwood and pine |
| blind | Smokehouse Creek | 2024 | TX | plains grass, few structures |

A fire is dropped only if it has no licence-clean damage record or no pre-fire fuels; a dropped fire is not replaced
and no fire changes set. Each drop is listed in the results with its reason. The blind set needs at least four fires
with damage records, at least one of them outside California, or the gate cannot be scored and the result is
"not scored".

**Seal.** Blind-fire damage records and perimeters sit in the data folder but are not read by any code until the
candidate's code and parameters are committed and that commit is written to `physics/fire/FREEZE.json`. The scoring
script refuses a blind fire if the candidate's commit differs from the freeze. One freeze per candidate; a second
freeze of the same candidate is a new candidate and is reported as such, with the first result kept.

## 2. What a candidate is given, and what it may not see

Given: ignition point and time (from the incident record); fuels, canopy and terrain from the LANDFIRE version that
precedes the fire; building footprints; weather. Weather is a hindcast (station observations, and HRRR analysis where
used), and every result says so: this scores fire behaviour given the weather, not forecast skill.

Not given: the final or any progression perimeter, satellite fire detections, damage records, post-fire fuels or
imagery, suppression actions. A candidate that reads any of these is void.

## 3. Candidates

- B0 base rate: every building gets the calibration fires' destroyed fraction.
- B1 federal risk map: USFS Wildfire Risk to Communities "Risk to Potential Structures" at the building, mapped to a
  probability by a one-variable logistic fit on calibration fires.
- B2 distance to wildland fuel: metres from the building to the nearest burnable non-urban fuel cell, same mapping.
- M1 spread only: Rothermel surface spread with crown fire, level set, our own code (and ELMFIRE as a reference
  implementation where it runs); a building is "reached" if fire arrives at its cell.
- M2 = M1 + ember transport and spot ignition, + structure ignition from flame, radiation and embers.
- M3 = M2 + structure-to-structure spread.
- M4 = M3 with wind and fire coupled at street scale (GPU).
Each candidate outputs, per building, a probability of destruction and (M1-M4) an arrival time, from an ensemble
over stated input uncertainty. A candidate with no ensemble states a single probability map and is scored the same.

## 4. Scores (fixed now)

Population A: buildings with a damage record. "Destroyed" is damage class above 50 %; everything else is "survived".
Population B: A plus every footprint within 2 km outside the final perimeter with no record, counted as survived
(tests whether a model stops the fire). The perimeter is used here only to define who is scored, the same for every
candidate.

1. **Bits per building** (primary): −log2 of the probability the candidate gave to what happened, probabilities
   clipped to [0.005, 0.995], via `codelen`. Reported per fire and pooled, next to B0, B1, B2.
2. **AUC** of destroyed against survived, per fire, populations A and B.
3. **Area overlap**: Jaccard and Sørensen of modelled against final burned area at 30 m, at the time of the final
   perimeter, to compare with published scores.
4. **Arrival time**, where timed observations exist (NIST Camp Fire points; dated progression perimeters): bits per
   reading for log(observed / modelled hours since ignition) on a 0.05 grid under a Gaussian with calibration-fit sd,
   and median absolute error in hours.
5. **Count**: ignited structures, modelled over observed.

## 5. Gate for "passes" (blind fires only, fixed now)

A candidate passes if all hold on the blind set:
- G1 pooled bits per building (population B) below each of B0, B1 and B2, and below each of them on at least
  two-thirds of the scored blind fires;
- G2 median AUC (population A) at least 0.05 above B1's and at least 0.70;
- G3 median Jaccard at least 0.51 (the top of the published Marshall range);
- G4 structure count within a factor of 1.5 on at least two-thirds of scored blind fires;
- G5 calibration: of buildings given 20-80 % the observed destroyed fraction lies within 15 points of the mean
  stated probability, pooled.
Failing any is a fail, reported as a result. The gate is not changed after a blind result is seen.

## 6. The compressor's part

For each candidate on calibration fires (and, after its freeze, on blind fires as a separate table):
- y1 = log(observed / modelled arrival time) per timed observation; y2 = observed − predicted destroyed fraction per
  300 m block with at least 5 scored buildings. Grid 0.05 for both.
- Vocabulary, one term each (families pay for their parameter): wind speed at 10 m; wind-aligned slope; fuel
  model class; dead fuel moisture from station RH and temperature; canopy cover; `ember(L)`: fuel upwind within
  distance L (L fitted 50 m-5 km) weighted exp(−x/L); building density within 100 m; `gap(d)`: share of
  neighbours closer than d (d fitted 3-30 m); roof and siding class where the record has them; hours since ignition;
  night; distance to the nearest road wider than 15 m (firebreak); per-fire offset.
- Reading rules: MDL search up to 4 terms through `physlib.engine`; a term counts only if it holds in hold-out both
  ways across fires (fit on half the calibration fires, test on the other half, and the reverse). The neighbour test
  (99 shuffles) says how much unnamed structure is left. A term that pays names physics the candidate lacks; that
  finding may drive the next candidate, which then needs its own freeze before any blind fire.
- Planted checks first: on synthetic fires from the candidate itself with one mechanism switched off (embers; slope;
  house-to-house), the search must name the missing mechanism and name nothing on an unaltered twin. If it cannot,
  its findings on real fires are not read.

## 7. Limits stated now

Calibration fires are spent for testing. Damage records outside California differ in classes and completeness; each
fire's record is described beside its score. Suppression and structure defence are not modelled and not seen, so
survival near engines reads as model error. Footprints may postdate a fire; the release date is reported.

## Amendments

**A1 (23 Nov 2026, after the data inventory, before any data file was opened by scoring code).** Seen: the list of
what was downloaded for each fire and each source's licence text; no perimeter, damage point or raster was read,
plotted or scored.
- Damage records that are openly licensed exist only for the four California fires (CAL FIRE DINS: Camp 23,624
  points, Tubbs 6,023, Eaton 18,428, Palisades 12,137). Boulder County and FEMA (Marshall) state no licence, Maui
  County (Lahaina) is not open, and Almeda, East Troublesome, Chimney Tops 2 and Smokehouse Creek have none. As
  section 1 stands, the blind set has two fires with damage records, both in California, so gates G1, G2, G4 and G5
  read **"not scored"** until at least two more blind fires, one outside California, have open damage records. The
  rule is not relaxed. A search for open records (FEMA, NIST, DesignSafe and state sources) is added; any found for
  a fire already in section 1 is used in that fire's existing set.
- G3 (area overlap) and the arrival-time score need only perimeters and are scored on every fire that has pre-fire
  fuels. Chimney Tops 2 has none yet (LANDFIRE 1.4.0 is archived, on request) and is dropped from G3 until it does.
- Fuels: Almeda and East Troublesome use LANDFIRE 2016 (the 2019 version is no longer served; 2020 includes the
  fires). Terrain is LANDFIRE 2020 for all fires (terrain does not carry a burn scar).
- B1 (federal risk map) is built on LANDFIRE 2020 fuels, so for fires of 2016-2020 it has seen the burn scar. It is
  scored as a baseline only on fires of 2021 or later (Eaton, Palisades; Marshall, Lahaina and Smokehouse Creek for
  area), and that is stated beside every B1 number. B0 and B2 are unaffected.
- Footprints are Overture release 2026-11-18.0, after every fire, so buildings destroyed and not rebuilt may be
  missing. For population A the damage record's own point is the building; footprints are joined to it where one
  exists within 15 m, and the share without a footprint is reported per fire.
- Ignition times marked APPROXIMATE in the data (Camp, Tubbs, Chimney Tops 2, Lahaina, Marshall) are replaced from the
  incident record or the official investigation, with the source cited, before any run of that fire.
- Reference code: ELMFIRE changed licence on 18 Jun 2026 (AGPL-3.0 with Commons Clause). Only the tag `2025.0717`
  (EPL-2.0) may be run as a reference, and no ELMFIRE code enters FireSim either way.
- DINS points carry addresses, parcel numbers and assessed values. They are used for scoring only; no per-address
  output is published.

**A2 (23 Nov 2026, before the file below was downloaded or opened).** Seen: the USGS catalogue page for "Wildfire
building destruction and exposure in the conterminous United States, 2002-2022" (released 16 Dec 2025,
doi.org/10.5066/P1QX6UXD, CC0 1.0): building points classed burned or unburned from pre- and post-fire aerial imagery,
inside each perimeter and a 2.4 km buffer, for the 362 fires with at least 10 buildings destroyed. Whether it holds
the section 1 fires is not yet known.
- For a section 1 fire with no DINS record, this release is its damage record: "burned" is destroyed, "unburned" is
  survived, and its 2.4 km buffer stands in for population B's 2 km. Where both this release and DINS exist (Camp,
  Tubbs), DINS scores and the agreement between the two is reported.
- A1's "not scored" for G1, G2, G4, G5 lifts only if this gives at least two more blind fires, one outside
  California, as A1 says. Lahaina (Hawaii) and the 2024-2025 fires are outside the release.
- The release's other fires are not added to either set by this amendment. Using them (a wider blind test across
  many fires) needs its own amendment naming the split rule before their outcomes are read.

**A3 (23 Nov 2026, after the USGS release was downloaded; its points were not opened).** Seen: the release's file
list, attribute names, licence text (CC0-1.0, use constraints "None"), and its per-fire summary table of exposed and
destroyed building counts for all 362 fires, which includes the section 1 fires Marshall, Almeda, East Troublesome,
Chimney Tops 2, Camp and Tubbs. So the destroyed totals of those fires are known before any run; G4 (count) is
read with that said beside it. No building point, perimeter or raster has been opened.
- With A2, blind fires with a damage record are Almeda, Eaton, Palisades and Chimney Tops 2. A1's condition (four,
  one outside California) is met only when Chimney Tops 2 has pre-fire fuels (LANDFIRE 1.4.0, on request). Until
  then the house-level gates stay "not scored" on three fires, and the three are reported.
- `expos_type` "Direct" (inside the perimeter or within 100 m) is population A for these fires; "Direct" plus
  "Indirect" is population B.
- Ignition times now come from official records for Camp, Tubbs, Lahaina and Chimney Tops 2 (the last is the time
  the fire was reported). Marshall's is still approximate; no Marshall run until an official time is cited.

**A4 (23 Nov 2026, before any planted run).** The planted checks of section 6, made concrete for the mechanisms
FireSim has today (commit pinned in the result). Embers and house-to-house spread get the same check when they exist.
- Truth: FireSim on 12 made-up landscapes (`firesim.synth`, seeds 20-31, never used before), 6 m/s wind, 10 m cells,
  90 min. Candidates: the same with one mechanism off: (a) slope (slope set to zero), (b) crown fire, (c) canopy
  sheltering of the wind. Twin: nothing off.
- Readings: 150 random points per landscape that both runs burn after minute 5. y = ln(truth arrival / candidate
  arrival) + noise N(0, 0.05), grid 0.01. The noise stands in for timing error in real observations and gives the
  twin something to code.
- Vocabulary, each averaged along the straight line from ignition to the point (the fire's time is a sum along its
  path): `slope_run` = tan(slope) squared times the cosine between upslope and the line (the slope factor's form);
  `slope_any` = tan squared; `crown_fuel` = share of the line under canopy with base height 3 m or less;
  `canopy` = share under any canopy; `shelter` = canopy cover times crown ratio / 3 (the sheltering fill);
  `grass`, `shrub`, `timber` = share in each fuel group; `wind_run` = cosine between wind and the line;
  `ln_dist` = log distance. Slope terms are one group, canopy terms (`crown_fuel`, `canopy`, `shelter`) are scored
  separately because telling crown fire from sheltering is part of the test.
- Pass, per candidate: the winning formula contains the planted mechanism's term (`slope_run` or `slope_any` for
  (a); `crown_fuel` for (b); `shelter` for (c)), it holds in hold-out both ways (seeds 20-25 against 26-31), and no
  term of another mechanism's group is in the winner. Twin passes if the winner has no term. A fail is reported as a
  limit of what the compressor can tell apart from arrival times; it then says which real-fire findings can be read.

**A5 (23 Nov 2026, before any real-fire run).** How a real fire is set up for candidates M1 to M3, fixed for the
first calibration fire (Camp) and used for every fire after it unless a later amendment says otherwise. What had been
seen when this was written: the file layout, grids, field names and label counts of the Camp inputs (no model output,
no overlay of any input on the perimeter or the damage record); the synthetic and closed-case results in FireSim
`sandbox/REPORT.md`; one end-to-end run of the runner on a made-up fire.
- **Grid.** LANDFIRE 30 m fuels and canopy; solver on 10 m cells (each fuel cell split 3 x 3), because 30 m solver
  cells failed the synthetic landscapes. Slope and upslope direction are computed from the LANDFIRE elevation layer
  on its own grid. Wind bearings are turned from true north to grid north (about 15 degrees in northern California).
- **Ignition.** One point at the place and time of the official record, radius 15 m. Camp: the origin in NIST TN
  2135 Appendix F (39.81461, -121.434004), 2018-11-08T14:33Z (CAL FIRE). The NIST timeline is otherwise an outcome
  record: only its origin row is read by a candidate.
- **Window.** The first 24 hours. Perimeter overlap is scored at every mapped perimeter time inside the window
  (GeoMAC incident perimeters; NASA FEDS satellite perimeters reported apart, they are 375 m estimates), not against
  the final perimeter, because suppression is not modelled and the final perimeter is days later. Buildings are
  scored on the whole record, which for a fire that kept destroying buildings after 24 hours counts against the
  candidate; the share of the record inside the 24-hour modelled or mapped area is reported beside it.
- **Weather.** Hourly means of the ASOS and RAWS stations in the fire folder. Wind: inverse-distance (power 2) mean
  of the station wind vectors at each place, ASOS 10 m wind divided by 1.15 to 20 ft, RAWS as read; gusts not used.
  Dead fuel moisture, one value per hour for the whole fire, from the inverse-distance mean temperature and humidity
  at the ignition point: EMC by Bradshaw et al. 1983 (INT-169) Appendix C, 1-hour = 1.03 EMC, 10-hour = the RAWS
  fuel stick where read, else 1.28 EMC, 100-hour = 1-hour + 2 points (the spacing of the Scott and Burgan scenarios).
  No fuel-level sun correction (INT-169 Table 6).
- **Live moisture.** Not measured. Per fire, one of the Scott and Burgan live scenarios, stated in the fire's config
  with the reason, chosen from the season and recent rain before any run of that fire. Camp: L1 (herbaceous 30 %,
  woody 60 %; fully cured: November, after a rainless autumn). Foliar moisture 100 %.
- **Buildings.** Positions from the USGS CC0 building points (the pre-fire inventory; amendment A2) for fires in
  that release, each a 150 m2 footprint. This replaces the Overture footprints of A1 for those fires: Overture's
  release is from 2026, so buildings destroyed and not rebuilt are missing from it. The runner reads positions for
  the model and keeps the burned/unburned field apart for scoring. For California fires the DINS record is scored
  as well, matched to the nearest building point within 30 m. For a blind fire this file is opened only after the
  freeze, as section 1 requires.
- **Ensemble.** M1 has no random part beyond house ignition by flame. M2/M3: seeds 0 to N-1, N stated per result;
  a building's probability is the share of runs in which it lights. Wind speed and direction error enter the
  ensemble only under a later amendment (the synthetic landscapes showed burned area changing up to 74 times
  between 4 and 8 m/s, so this matters and is stated as a limit of the first runs).
- **Calibration.** The ember and house numbers in FireSim `embers.PRIORS` and `structures.PRIORS` are starting
  guesses. The first Camp runs use them as they stand and are reported as such. Fitting them is done on calibration
  fires only, by bits per building, and the fitted values and the runs tried are listed in the findings.
- **Runs.** FireSim `scripts/run_fire.py` with `fires/<fire>.json`, on THE-COW; every result pins the FireSim
  commit and refuses nothing silently (a dirty tree is recorded in the result).

**A6 (23 Nov 2026, after the first Camp runs, before any HRRR value was read).** What had been seen: the three
first Camp runs under A5 (FireSim f8a466b, `results/camp_2018/`), which failed. Spread only: 91 km2 against 376 mapped
at 21 h, overlap (Jaccard) 0.16, building AUC 0.51. With embers and houses, one seed, uncalibrated: 332 km2, Jaccard
0.26, AUC 0.52, 3.96 bits per building against 0.99 for the fire's own burned share. The modelled fire ran
south-southwest and was far too slow in the first 9 hours (10 km2 against about 300); the mapped fire ran west.
Reading: the wind input. The inverse-distance mean blends the canyon station (Jarbo Gap, wind from the north-north-
east) with valley stations (from the north-north-west), uses 10-minute or 2-minute means of 3 to 6 m/s, and no gusts.
- **Wind source W2.** NOAA HRRR analysis (hour f00, 3 km, US government work, public domain), 10 m wind components
  and surface gust, fetched from NOAA's open archive, turned from the HRRR grid to true north to the fire grid,
  interpolated bilinearly, divided by 1.15 to 20 ft. This replaces station wind W1 for candidates M1 to M3; W1
  results stay on record. Dead fuel moisture stays as in A5 (stations).
- **Gust share g.** Effective wind = mean + g x (gust - mean), direction unchanged. g is a calibrated number: 0 and
  0.5 are run on Camp, and the one with the lower bits per building (ties: higher Jaccard at the 21 h satellite
  perimeter) is carried to the other calibration fires, where it is checked, not refitted, before any freeze.
- **Check of the source, reported with every W2 result:** HRRR 10 m wind at the stations against the station
  readings over the window (mean speed ratio and mean direction difference per station). This is a description, not
  a gate.
- **Perimeters.** The GeoMAC outline stamped 2018-11-08 17:54Z carries 222 km2 at 3.35 h after ignition, which the
  9.45 h outlines (285 and 331 km2) and the incident record make implausible as a mapping time. It is reported but
  left out of any pooled perimeter score, here and for any outline whose stamped area exceeds the next later
  outline's area times 0.75 while being under 4 hours old. The rule is stated now and applied by time and area only.
- **Blind fires.** W2 is weather, allowed by section 2 (hindcast, stated). HRRR starts in 2014 (v1) and is used at
  whatever version the archive holds for the date; a fire with no HRRR hour falls back to W1 and says so.
- A terrain-following wind at finer scale than 3 km (WindSim, candidate M4's part) is not in W2.

**A7 (24 Nov 2026, after the six Camp runs in FINDINGS-FIRE.md, before any further real-fire run).** What had been
seen: those six runs. A6's rule for the gust share picked 0.5 on bits per building while that run burned 2.5 times
the mapped area; with one seed the rule only counts houses. It is replaced, and the pick is not used.
- Calibrated numbers (gust share, and the ember and house numbers in FireSim `PRIORS`) are fitted together on the
  calibration fires only, with ensembles of at least 8 seeds so that building probabilities are not 0 or 1.
- Fitting score, lower is better: bits per building (population B) plus bits for the burned area, the latter being
  the cost of coding each 30 m cell inside the box as burned or not at the latest satellite or incident perimeter
  inside the window, under the ensemble's burn share for that cell (clipped as buildings are), divided by the number
  of buildings so that the two parts are on one scale. A run that burns the whole map pays for it.
- The fitted values, every setting tried and its score are listed in the findings. A setting is fitted on Camp and
  Tubbs and then checked, unchanged, on Marshall and East Troublesome before any freeze.
- Shorter or cropped runs may be used to search (stated per result); the reported calibration scores are full runs.

**A8 (24 Nov 2026, after the Camp reruns and 3-seed ensemble in FINDINGS-FIRE.md, before any run that uses a road
rule or the new fitting score).** What had been seen: the Camp run with gust share 0 and the incremental band
(one seed: 345 km2 at 21 h, Jaccard 0.54, AUC 0.67, 2.59 bits per building, A7 score 65.0) and its 3-seed ensemble
(375, 393 and 463 km2; 1.80 bits, AUC 0.735, A7 score 61.3). Two things in them prompt this amendment.
- Roads. LANDFIRE marks roads as lines of non-burnable cells one 30 m cell wide (codes 91 and 99). FireSim's
  surface spread cannot cross a non-burnable cell, so a grass field ringed by roads burns only if an ember lands in
  it (straight-edged patches in the gust 0.5 run; the map `sw_corner_fuel.png`). A two-lane road is far narrower
  than 30 m, and real grass fires in wind cross such roads. Rule R1, an option that is off unless asked for:
  - A thin cell is a 30 m cell of code 91 or 99 with burnable cells on both sides along at least one of the four
    axes through it (north-south, east-west, the two diagonals). Blocks two or more cells thick along all four
    axes (towns, lakes, rock, farm fields of code 93) are untouched, as are water (98) and snow (92).
  - A thin cell takes the fuel model of the lower-numbered of the two burnable cells of the first such axis
    (order as listed). In each hour it burns as that fuel if the flame length that fuel would have there is at
    least L_cross, and is non-burnable in that hour otherwise. Embers cannot start a fire on a thin cell.
  - L_cross is one more fitted number under A7, tried at 0 m (roads never stop fire), 1 m and 2 m, against R1
    off. These values are unsourced priors; no firebreak study has been opened for them.
  - Sandbox case S14 (FireSim `sandbox/CASES.md`), written before it runs, fixes what R1 must do on a made-up
    strip. With R1 off every earlier result is bit-identical.
- Fitting score. In the A7 score the area part was 59.5 against 1.80 for buildings, so buildings hardly count,
  as A7 said would happen; the size of the imbalance (33 to 1) is now known. From here the fitting score is the
  sum of two ratios, each 1.0 for a forecast with no skill: bits per building over the bits of this fire's own
  destroyed share, plus bits per 30 m cell (burned or not at the A7 perimeter) over the bits of the mapped
  burned share of the box. Lower is better. The A7 score is still printed beside it. This is a fitting score for
  calibration fires only; section 4 scores and section 5 gates are unchanged.
- Perimeter overlap is reported for every seed (it was seed 0 only).
- Tubbs is run with the same setup as Camp (A5, A6 wind W2): ignition from the official record, stated in its
  config with the source, 24 h window.

**A9 (24 Nov 2026, after the three Camp road-rule runs, before any search run or Tubbs run).** What had been seen:
Camp, one seed each, gust share 0, R1 at L_cross 0, 1 and 2 m (FINDINGS-FIRE.md): 479 to 485 km2 burned against
345 to 463 with R1 off, area at 9.45 h up from 153 to about 208 km2 (mapped 285 to 331), overlap at 21 h 0.48 to
0.51 against 0.54, AUC 0.69 to 0.71. The three L_cross values differ by less than seeds do. Also seen: the Tubbs
data folder has no mapped outline before 35 h after ignition and no satellite outline set.
- R1 is not decided by those runs. L_cross 1 and 2 m are dropped (no measurable difference from 0); the search
  carries R1 off and R1 with L_cross 0.
- Search stage 1, Camp only, cheap runs to find where to look: 10 h window, 10 m cells, 2 seeds per setting,
  ranked on the area ratio of A8 at the satellite outline at 9.45 h alone (the building record is not timed, so
  buildings cannot be scored at 10 h; their numbers are printed, not ranked). Settings: gust share 0, 0.25, 0.5;
  ember median throw 150 m (prior) and 400 m; R1 off and on. Twelve settings. Runs that do not fit the time cap
  are listed as not run.
- Stage 2: the best three stage-1 settings run 24 h with 3 seeds and are ranked on the A8 score. Stage 3 is A7's
  fit proper (8 or more seeds, Camp and Tubbs). Every setting tried is listed with its score.
- Tubbs: 44 h window so that the first three incident outlines (35.25, 40.9 and 43.0 h) fall inside; the A7
  outline is the last of these. The satellite fire detections (VIIRS 375 m points) in the first 24 h are shown
  on the map as a check of the first night and are not scored. An outline's edit time is not a fire time; only
  the progression file's times are used.

**A10 (24 Nov 2026, after search stage 1 and the Camp transects, before any run with wind aloft).** What had been
seen: stage 1 fitted only two settings in its time cap (FINDINGS-FIRE.md): at 10 h the road rule lifts burned area
from 159 to 217 km2 but the area ratio gets worse (1.28 to 1.43), because the added area is in the wrong place.
The modelled fire heads south-west in a wide blob; the mapped fire ran west in a long narrow run through Paradise
to the edge of Chico. Tables of the model's own inputs along the line from the ignition through Paradise toward
Chico (no outcome data) show why: the HRRR 10 m wind at the ignition blows about 38 degrees to the left of that
line; over Paradise it falls to 1 to 3 m/s by hour 4; west of Paradise it blows back toward the fire (the valley
wind). Timber litter under canopy spreads at about 1 m/min there. So in the model nothing carries fire west.
- Reasoning written before any test: lofted embers ride the wind at plume height, not the 20-ft wind. In a
  downslope windstorm the flow aloft keeps its direction and speed over ground where the surface wind is weak or
  reversed. Ember transport (throw distance and direction) may therefore use wind aloft; surface spread keeps the
  20-ft wind of A6.
- Options, all from the same HRRR analysis file (no new source): E0 embers on the 20-ft wind (as now); E80 on the
  wind at 80 m above ground; E850 on the 850 hPa wind. The winds aloft enter as they are (no gust share, no
  height adjustment). This is one more choice fitted under A7/A9, on Camp and Tubbs, and it must hold unchanged on
  Marshall and East Troublesome before a freeze.
- The throw-distance law is unchanged (distance scales with wind speed), so a faster wind aloft also throws
  further; the ember median distance is fitted together with this choice, starting from the prior 150 m.
- First look, Camp 10 h, 2 seeds, gust share 0, road rule on at L_cross 0: E0 (already run), E80, E850, each at
  ember median 150 m. Ranked on the area ratio at the satellite outline at 9.45 h as in A9 stage 1.
- A stated risk: this is a second fix found by looking at Camp. If it helps Camp and not Tubbs it is dropped.

**A11 (24 Nov 2026, after Camp stage 2 and the Tubbs cross-check of A10, before any run of the option below).**
What had been seen (FINDINGS-FIRE.md): Camp 24 h, 3 seeds, embers on the 850 hPa wind: overlap at 21.45 h 0.51 to
0.61, cells beat no skill, 1.64 bits per building, AUC 0.736, A8 score 2.57. Tubbs 44 h, 2 seeds: with embers on
the 20-ft wind 1.9 times the mapped area, overlap 0.44, AUC 0.753, A8 4.08; with embers on the 850 hPa wind
worse on every score (overlap 0.32 to 0.39, AUC 0.657, A8 6.47), the extra fire going north-east behind the
ignition over the later, calm hours.
- By A10's own rule, E850 as tested is dropped: it helps Camp and hurts Tubbs. E80 is dropped too (little gain).
- A narrower hypothesis, written before any test: how high an ember rides depends on how hard the fire under it
  burns. A weak fire's embers stay in the surface wind; only an intense fire lofts them into the flow aloft. In
  E850 every ember, even from a creeping fire in the calm second day of Tubbs, was carried by the 850 hPa wind.
  Option EP: the ember's wind is the vector blend (1 - w) x 20-ft wind + w x 850 hPa wind, with
  w = min(1, I / I_loft)^(2/3), I the fireline intensity of the cell (or house) that throws it. The 2/3 power is
  the usual scaling of plume rise with heat release, taken as a form only; I_loft is an unsourced prior, tried at
  10 and 30 MW/m.
- Test, same as A10 and decided the same way: Camp 24 h 3 seeds and Tubbs 44 h 2 seeds, against E0 on each. EP
  is kept only if it does not make Tubbs worse than E0 on the A8 score (beyond seed spread) and still improves
  Camp. Otherwise embers stay on the 20-ft wind and the miss on Camp is carried as a stated limit until the wind
  comes from WindSim (candidate M4).
- Stated risk: this is the third wind fix found on these two fires. It is the last one tried before the freeze.
- Tubbs overrun, noted not fixed: with E0 the model burns 1.9 times the mapped area by 43 h and 2.2 times the
  houses. Most of the mapped fire burned in the first night; the model keeps spreading for 30 more hours with no
  suppression, which it does not model (section 7). Tubbs is therefore also scored on the first night: the
  share of satellite fire detections (VIIRS 375 m, clipped to the final Tubbs outline plus 500 m so that the
  other fires of that night are left out) at the 10:15Z pass on 9 Oct (5.5 h) that fall on cells the model has
  burned by then, and the modelled area at that time. Reported beside the outlines, not part of the A8 score.

**A12 (24 Nov 2026, after A11's results and a table of modelled house ignition times, before any run of the rule
below).** What had been seen: Tubbs E0, 2 seeds: 11,619 houses modelled destroyed against 5,185 recorded. By
modelled ignition time, 94 % of the recorded-destroyed houses the model lights are lit in the first 9 h, while the
20-ft wind where the houses burned is 8 to 12 m/s; after hour 8 that wind is 1 to 3 m/s for the rest of the run,
and in that calm the model lights 4,646 houses that stood against 231 that burned. (It also lights about 6,200
houses that stood during the first 9 h; this amendment does not address those.) Camp: 58 % of modelled losses
fall at 12 to 24 h, when the model's wind over Paradise is 7 to 9 m/s; in hours 3 to 10 it is 0.5 to 5 m/s there.
- Reasoning, written before any test: in FireSim a burning house lights its neighbours and throws brands at a
  rate that does not depend on wind. Fire spreading house to house through a town is a wind-driven event; in
  calm air separation distances and crews hold it. Rule H1, off by default: the neighbour strength k_s and the
  number of brands a burning house throws are both multiplied by min(1, U / U_ref)^2, U the 20-ft wind at the
  burning house at its ignition time. U_ref = 10 m/s. Both numbers are unsourced priors; one setting is tried.
- Test: Tubbs 44 h 2 seeds and Camp 24 h 3 seeds, embers on the 20-ft wind, road rule on, gust share 0, against
  the same without H1 (for Camp that pairing is run fresh, since the earlier E0 ensemble had the road rule off).
  H1 is kept if the A8 score on Tubbs improves by more than the seed spread and Camp's does not worsen by more
  than its seed spread. Predicted before running: Tubbs improves; Camp may worsen, because the HRRR wind over
  Paradise is weak in the hours when the town burned.
- This does not model suppression. The limit in section 7 stands.

**A13 (24 Nov 2026, after A12's result, before any station table is read).** What had been seen: four wind-dependent
changes (E80, E850, EP, H1) each helped one calibration fire and hurt the other. The modelled wind over Paradise
is 0.5 to 5 m/s in the hours the town burned. The only station comparisons seen so far are the five or six
stations in each fire's config, as 24 h means (HRRR over station speed 0.80 to 1.94 on Camp, 0.64 to 2.13 on
Tubbs).
- Wind is now checked against stations alone, with no fire outcome in the loop. For each calibration fire's
  window, every ASOS and RAWS station inside the fire box plus 0.75 degrees is compared hour by hour with the
  HRRR analysis at the nearest lattice point: 10 m speed and direction, surface gust against the station's peak
  gust, and the 80 m and 850 hPa speeds for reference (FireSim `scripts/wind_check.py`).
- Rules fixed before the tables are read, the same for every fire:
  - Speed scale. If at stations whose observed mean is 5 m/s or more the median HRRR-to-station speed ratio is
    below 0.85 on both Camp and Tubbs, the surface wind is multiplied by 1 / (the mean of the two medians) in all
    fire runs. If it is 0.85 to 1.15 on both, no scale. Anything else: no scale, and the disagreement is reported.
  - Gusts. If the median HRRR-to-station gust ratio at those stations is 0.85 to 1.15 on both fires, the HRRR
    gust is taken as sound and the gust share stays a fitted number (A7); otherwise the gust share is fixed at 0.
  - Terrain. If the speed ratio falls with station height above the HRRR terrain (correlation below -0.5 on
    both fires, at least 8 stations each), a height correction is designed under a new amendment; otherwise not.
- Stations are few and sit where stations sit (airports, ridges). The check can show a bias; it cannot show the
  wind in a place with no station, such as Paradise. That limit stays stated.

**A14 (24 Nov 2026, after A12's results, before any error table of a real fire is built or read).** Kyle's
directive of this date: "when we run into issues, we should always try to update compressor to include formulas for
the specific domain, and then run it against the model." What had been seen: the result files of the runs listed in
the findings (areas, overlaps, building bits, detection shares), the Camp wind transects, and that four
wind-dependent changes each helped one fire and hurt the other. No per-point error table of a real fire exists yet.
Section 6 is carried out now on the two calibration fires that have runs, with these additions.
- Model runs read: the priors with the road rule on and embers on the 20-ft wind (E0), seed 0, Camp 24 h and
  Tubbs 44 h. Tables come from FireSim `scripts/error_table.py`; the search from `physics/fire_real.py` here.
- Three error tables per fire, on a 300 m lattice of the 30 m grid (water left out):
  - T1 arrival: points that both the record and the model show burned. Observed arrival = the time of the first
    outline or satellite pass (a detection within 190 m) that shows the point burned, so it is an upper bound read
    on a coarse clock. y = ln(observed / modelled arrival), modelled time floored at 10 min. Grid 0.05.
  - T2 reach: points that the record or the model shows burned by the last outline inside the run. y = +1 where
    only the model burned (overrun), -1 where only the record did (missed), 0 where both. Grid 0.25.
  - T3 houses: 300 m blocks with at least 5 scored buildings. y = observed minus modelled destroyed share. Grid
    0.05. Blocks carry no coordinates, addresses or parcel facts.
- Fire formulas added to the term library (`physlib/terms.py`, list `FIRE`), each read at the point over the hours
  before it burned, or along the straight line from the ignition:
  - wind: ln of the 10 m speed (Rothermel's wind factor is a power of speed, so a wrong exponent or a speed bias
    shows as a slope on ln U); ln(850 hPa speed / 10 m speed) (strong wind aloft that the surface analysis does not
    bring down); lee descent, the fall of the ground along the 850 hPa wind over 1 km and over 5 km (downslope
    windstorm); ground height above the weather model's own terrain; the share of the ignition-to-point line that
    runs with the wind.
  - calm creep and burnout: the share of hours with wind under 2 m/s; the share of hours at night; ln hours since
    ignition; hours of daylight after the first 9 h (when crews work); distance to the nearest road line.
  - fuel and terrain along the line: shares of grass, shrub, timber, non-burnable and developed cells; canopy
    cover; slope along the run (tan squared times cos) and slope of any aspect.
  - moisture: dead 1-h fuel moisture and relative humidity over the hours before the point burned.
  - embers: `ember(L)`, canopy fuel upwind within L weighted exp(-x/L), L from 100 m to 3 km.
  - houses (T3 only): buildings within 100 m; `gap(d)`, the share of buildings whose nearest neighbour is closer
    than d, d from 3 to 30 m; the block's modelled share itself (contrast: the model over- or under-states its own
    range); the modelled share lit by embers, flame and neighbours.
  - a per-fire offset in every table.
- Reading rules, fixed now. The search is `physlib.guards.analyse` with up to 4 terms. Points 300 m apart are not
  independent, so resampling and shuffles go by 3 km blocks. A term is a finding only if all four hold: it is in
  the winning formula on the two fires pooled; it transfers both ways (fitted on Camp it shortens the code on
  Tubbs, and the reverse); the block bootstrap (30 resamples) picks its group at least half the time; and the
  shuffled-null search (19 shuffles) never saves as many bits. A term that wins on one fire only is reported as
  that fire's lead and drives nothing.
- Planted check on the real tables, before the real answers are read: for each of five terms (ln wind, lee
  descent, calm share, ember(L), gap(d)) a made-up error equal to that term times a known coefficient plus
  shuffled noise of the real error's spread is searched; the term's group must be named, and a noise-only twin must
  name nothing. This tests whether these columns can be told apart on these fires; it is weaker than A4, which
  switched a mechanism off inside the model. A term group that fails its planted check is not read on the real
  errors.
- What a finding may do: name the next change to FireSim or to its wind input, which then needs its own amendment
  and the usual Camp and Tubbs test. No coefficient fitted by the search goes into FireSim. Both fires are
  calibration fires, so nothing here is a validation result.
- Stated limits: the observed clock is coarse (two to four outlines or passes per day), so T1 cannot see errors
  shorter than the gap between passes; T2 treats the record as complete, though outlines can include unburned
  islands and passes miss cool or hidden fire; two fires give one transfer test in each direction and no more.
- A14 note (24 Nov 2026, same day, after the code ran on a made-up fire only, before any real table exists). How
  the code carries out the rules above, where the text left room: hourly inputs are averaged over the hours before
  the observed arrival in T1, and over the whole window to the last outline in T2 and T3, because a point that only
  the model burned has no observed time. In T1 the term ln(observed hours) holds the observed time that the error
  itself is built from, so it is entered as bookkeeping and can never be a finding; T2 and T3 use ln(distance from
  the ignition) for the same question. Each fire's mean error is taken out before the search and reported as that
  fire's level (the per-fire offset). The search runs with the engine's standard limit of 5 terms, not 4, grammar
  off. Noise for the planted checks and the null is the real error with its 3 km block means dealt to other blocks
  and the remainders shuffled inside each block; a planted term is given half the real error's spread. Camp's
  house labels are the USGS building-loss points, as in every Camp run. HRRR relative humidity is not used; the
  humidity and moisture inputs are the station values the model itself read.

**A15 (24 Nov 2026, before A13's station tables are read and before any WindSim run for a fire).** Kyle, same day:
"if we can incorporate windsim into it at all, that'd be pretty cool". What had been seen: the Camp transects
(the 10 m analysis wind is 0.5 to 5 m/s over Paradise while the 850 hPa wind holds 10 to 19 m/s), and the WindSim
thread's notes on what its terrain solver needs at this size. No WindSim run on fire terrain exists.
- What is built: wind option W3 for FireSim, `--wind windsim`. WindSim's steady RANS solver is run on terrain alone
  (LANDFIRE elevation, roughness from the fuel and canopy layers, no buildings) over a Camp sub-domain in UTM 10N
  that holds the ignition, Concow, Paradise and the canyon mouths: longitude -121.70 to -121.38, latitude 39.68 to
  39.88. Cells about 150 m, first cell 15 to 25 m tall, inflow from 30, 45 and 60 degrees (the range of the 850 hPa
  wind in the first ten hours). CPU only, each run capped at 2 hours.
- How the wind is made: each run gives a speed-up map S (10 m speed over the run's own 80 m speed averaged on the
  upwind third of the domain) and a turning map. For fire hour h the reference is the HRRR 80 m wind averaged over
  the same upwind third; the 10 m wind at a cell is S times the reference speed, turned by the turning map, with S
  and turning interpolated between the three bearings. Hours whose reference bearing is outside 15 to 75 degrees,
  and cells outside the sub-domain, keep the HRRR 10 m wind. Nothing is fitted.
- Scored on stations before any fire run reads it, with A13's station set inside the sub-domain and hours with an
  observed speed of 3 m/s or more: RMSE of speed, median ratio and mean direction error, for W3 and for the plain
  HRRR 10 m wind, pooled and split into windward and lee stations. A station is lee if the ground 5 km upwind
  (along that hour's reference bearing) is more than 100 m higher than the station.
- Rule: W3 goes into a Camp fire test only if its pooled speed RMSE is at least 10 % lower than HRRR's and it is
  not more than 10 % worse in either class. With fewer than 4 stations in the sub-domain the check is reported as
  too thin to decide, and W3 is not used. A Camp fire test with W3, if earned, is E0 priors against the same run on
  HRRR wind, 3 seeds, read on the A8 score; Tubbs needs its own domain and the same station rule before W3 counts
  for anything.
- Predicted before running: W3 beats HRRR at ridge and windward stations and fails in the lee, because a neutral
  steady solver has no stable layer and so no downslope windstorm or gap jet. If so, that failure is the finding,
  and the next step is a stability term, not a tuned speed-up.
- A15 note (24 Nov 2026, same day, code written and tested on made-up runs only; no WindSim terrain run exists).
  Cells are 200 m, not 150 m, with a 20 m cell on the ground, so that one bearing fits the 2-hour cap on 8 cores
  (about 2 million cells); the domain is a 52 km square turned with the wind, flattened over its outer 4 km. The
  HRRR reference for an hour is taken over the upwind third of the middle (45 degree) run for every bearing. A
  reference bearing up to 15 degrees outside 30 to 60 uses the nearest run with the hour's own bearing. W3 ignores
  the gust share. Code: WindSim `d72ebc3` (terrain-only cases, `projects/camp_fire_terrain.yml`), FireSim
  `firesim/windsim.py` and `run_fire.py --windsim`.
- A15 note 2 (24 Nov 2026, after the WindSim thread's review of the code, still before any terrain run). Changes
  at WindSim `c31a54b`: terrain and roughness are fetched over the square that holds the turned domain, and the
  domain's edges follow a plane from the inlet side's median ground level to the outlet side's, instead of one
  level all round, so a wind off high ground does not meet a made-up ramp. Stated limits added: the inflow is a
  neutral log law with no Coriolis turning and no capping inversion (the inversion is what makes a downslope jet);
  roughness in forest is up to 2 m with no displacement height, so the model's 10 m wind there is near canopy top
  while RAWS masts stand in clearings. The rule is read on the 10 m wind as modelled; a second table, reported
  beside it and deciding nothing, brings the model's 80 m wind down to 10 m over a clearing roughness of 0.1 m with
  the log law. The 10 m speed along the line from the inlet to Paradise is drawn for each run so that an edge
  artefact would show. checkMesh's worst non-orthogonality is reported; above 70 the run is repeated with two
  non-orthogonal correctors before it is read.


### A16 (24 Nov 2026, 8:50 PM ET): a wider terrain wind check, a contrast form of W3, and the overrun

Seen before writing this: A15's first station score (2 stations inside the 28 km focus square, W3 about twice too
fast at both, too thin by A15's rule, W3 not used) and the x1.30 reruns (Camp A8 2.81 to 3.48, Tubbs 4.08 to 6.01;
both fires burn two to two and a half times the mapped area). Both are in `FINDINGS-FIRE.md`. No blind fire has
been read.

Part 1, the wind. Weather only; no fire run reads it until its rule is met.
- W3c ("contrast form"): the 10 m wind is HRRR's own 10 m wind times S / mean(S), where S is the terrain run's
  10 m speed over its 80 m reference as in A15 and mean(S) is S averaged over the 3 km HRRR cell around the point
  (a 3 km box mean on the terrain grid). The level stays HRRR's; the terrain run supplies only the pattern inside
  each HRRR cell. Direction is the terrain run's turning added to HRRR's 10 m direction. W3 as in A15 is scored
  beside it and stays unused.
- Domain: one Camp terrain project wide enough for the A13 stations: a 120 km focus square on the same centre,
  12 km margin, 500 m cells, 20 m first cell, top 12 km, the same three bearings (30, 45, 60 degrees). Each run
  must fit A12's 2-hour CPU cap on 8 cores; if the mesh passes 2.5 million cells the focus square is cut to
  100 km, and that is said in the result.
- Score, same hours and 3 m/s floor as A15: speed RMSE, median ratio and direction error for HRRR, W3 and W3c,
  pooled and split windward and lee.
- Rule: W3c earns a Camp fire test only with 8 or more stations inside, pooled speed RMSE at least 10 % under
  HRRR's, and not more than 10 % worse in either class. Fewer than 8 stations is "too thin" and nothing changes.
  If earned, the test is A15's (E0, 3 seeds, A8 score against the same run on HRRR wind) with the x1.30 scale off,
  because the scale and the contrast would otherwise correct the same thing twice.
- Predicted before running: W3c beats HRRR at sheltered and valley stations (where A13 found HRRR 2 to 8 times too
  fast) and gains little on ridges; W3 stays about twice too fast everywhere.

Part 2, the overrun. Under the directive of 24 Nov the next step is terms, then the search, before any setting.
- New inputs in the T2 table (FireSim `scripts/error_table.py`), all from the run and the public record, none
  from the blind fires: `flank` (sine of the angle between the hour-weighted wind and the line from the ignition
  to the point, 0 on the head axis, 1 on the flank), `back` (1 if the point is upwind of the ignition), `late`
  (share of the window already gone when the model arrives), and `edge_age` (hours between the model's arrival and
  the end of the window).
- New terms in `physlib.terms.FIRE`: `flank_spread`, `backing_spread`, `late_arrival`, `burn_duration`, each with
  its formula and plain meaning. A planted check on each runs before the real errors are read, and the A14 rules
  for a finding stand unchanged (two-way transfer, bootstrap share, block nulls, noise twin).
- Predicted before running: the overrun sits on the flanks and behind the ignition and late in the window (the
  model's flank and backing fire never go out, and nobody holds a line), so `flank_spread` and `late_arrival` are
  named on both fires. If neither transfers, the overrun is not a shape the model's own inputs explain, and the
  next step is the two extra calibration fires, not a spread limit.
- Nothing fitted goes into FireSim from this. A term that pays becomes a spread rule only through its own
  amendment, tested on Marshall and East Troublesome before any blind fire.
- A16 note (24 Nov 2026, 9:05 PM ET, before the search is run). The four overrun inputs need no new run: `flank`
  and `back` follow from the hour-weighted wind cosine already in the A14 tables (`run_all`: flank is
  sqrt(1 - run_all^2), back is 1 where run_all < 0), and `late` and `edge_age` from the model's arrival time and
  the window's end. `late` and `edge_age` exist only where the model burned, and on the full T2 table "the model
  never arrived" would by itself mark every missed point, so they are searched on a new table T2o: the points the
  model burned by the last outline, y = 1 where the record does not show them burned and 0 where it does, each
  fire's mean removed. `flank_spread` and `backing_spread` are searched on T2 and T2o. T1 and T3 are not rerun.
  The tables are the A14 ones (E0 runs on the plain HRRR wind). Output: `results/physics/fire_real_a16.json`.
- A16 note 2 (24 Nov 2026, 9:35 PM ET, before any wide terrain run). Mesh arithmetic done first: a 120 km focus
  square needs a 180 km turned domain, about 4.7 million cells at 500 m, and the 100 km cut still gives about
  3 million. So the project (`projects/camp_fire_terrain_wide.yml` in WindSim) is a 96 km focus square in a 144 km
  turned domain with 600 m cells (about 2 million cells), DEM at 120 m, top 12 km. A station counts when it is
  inside a run's inner square (4 km in from its edge) for all three bearings. The 3 km box mean is 5 cells.
  Code: FireSim `firesim/windsim.py` (`contrast=True`, `box_mean`) and `scripts/wind_check_w3.py` (column `w3c`).
- A16 note 3 (24 Nov 2026, 10:00 PM ET, no terrain run yet). The wide domain's relief is 3,153 m (valley floor to
  Lassen), and WindSim refuses a top under 4 times the relief, so the top is 13 km, not 12. Nothing else changes.

### A17 (25 Nov 2026, 12:05 AM ET): the free-burning window (Kyle: "can we test fires up until intervention?")

Seen before writing this: every run's area and overlap at each mapped time (they are in each `result.json`: Camp
at 3.35, 9.45 and 21.45 h; Tubbs satellite passes from 5.5 h and outlines from 35 h), and A16 part 2's lead that
the model's late ground is its wrong ground. Not yet seen: the hour-by-hour station wind series, and how much of
Tubbs's modelled fire at 5.5 h lies inside the final outline.

- Why: the model has no crews, no burnout and no end to a wind event's run except the weather it is given. A
  score at the last outline mixes two questions: does the fire spread right while nothing holds it, and does it
  stop when the real one did. They need different fixes, so they are read apart.
- The cut, from weather only: the end of the wind event. Stations are A13's windy class (window mean of 5 m/s or
  more) in `results/wind_check/<fire>.csv`. Take the hourly mean of their observed speed and its 3-hour running
  mean; the event ends at the first hour after the peak from which that running mean stays under half its peak to
  the end of the window. If it never does, the cut is the end of the window. Reported beside it and deciding
  nothing: the first containment figure in the public incident status reports, once opened.
- Free-burning score: at each mapped time up to and including the first one after the cut, the area ratio
  (model / mapped) and the overlap (Jaccard). For a fire with no outline that early (Tubbs), the share of the
  ground the model has burned at each satellite pass before the cut that lies outside the final outline (certain
  overrun), and the share of that pass's detections on the modelled fire. Houses have no time in the record, so
  the house score stays whole-window.
- What it decides: nothing at the gate (section 5 stands, read at the last outline on the blind fires). From
  here each calibration run is reported with both readings, and a spread or wind setting is judged on the
  free-burning score while a stopping rule (night recovery, crews, burnout), which needs its own amendment, is
  judged on the growth after the cut.
- Predicted before computing the cut: both events end 8 to 12 hours after ignition; before it the x1.30 wind is
  the better of the two on Camp, and after it the modelled fires roughly double while the mapped ones grow under
  a fifth.

### A18 (25 Nov 2026, 9:20 AM ET): containment, fires that ran unheld, and a stopping term that needs no crew record

Kyle, 25 Nov: "I think the fire should have the containment times ... containment times aren't going to be
included in the model though either. So are there wildfires that weren't contained that we can try to replicate?"

What the record says (pages opened today; news figures, to be replaced by the daily incident status reports once
their licence is confirmed, which the dataset's page did not show):
- Camp: "five percent contained" at 70,000 acres in a report updated 9 Nov 2018 2:28 PM EST, about 29 hours
  after ignition (PBS NewsHour), and still 5 percent at 90,000 acres that evening (ABC30). No containment figure
  falls inside the 24-hour window.
- Tubbs: 0 % on 9 and 10 October, 10 % on 11 October (Wikipedia's table, whose prose differs by a day in places).
  The 44-hour window ends on 10 October: 0 % throughout.
- So inside the windows already scored, both fires were officially uncontained. Containment percent cannot be
  the stopping rule for them: the mapped fires slowed with no line around them. Crews defending houses and
  holding flanks are not in that figure.

Fires that ran unheld, both already calibration fires in section 1, are the pure-physics test:
- Marshall, 30 Dec 2021: "two reported initial ignition points, occurring at 18:08 and 19:00 UTC" (Juliano et
  al. 2023, Geophysical Research Letters); "wind gusts over 50 m/s made it impossible to get the flames under
  control", gusts "finally weakening to less than 25 m/s by 1930 LT" and "the real break" a cold front "around
  0100 LT 31 December"; "burned through 24 km2" (Benjamin et al. 2023, Weather and Forecasting). These published
  ignition times lift A5's hold on Marshall runs. Window: 18:08 UTC 30 Dec to 08:00 UTC 31 Dec (14 hours),
  scored on area at every mapped time and at the end; houses are not scored (no licence stated for the damage
  record, section 1 note).
- East Troublesome, the run of 21 to 22 October 2020: "growing from 30,000 acres to 170,000 acres in about 24
  hours" (NASA Earth Observatory); "you couldn't have stopped it" (Grand Lake fire marshal, CPR News); snow on 25
  October slowed it. The run starts from the last outline mapped before the wind (the model is lit over that
  whole outline, a new start mode) and is scored at each outline to the first one after the wind eases by A17's
  rule.
- Both use E0 priors, HRRR wind as analysed and with A13's x1.30, 3 seeds, and are read on A17's free-burning
  score and on what happens after the wind eases. Predicted: with x1.30 the area ratio during the run is between
  0.5 and 1.5 on both; after the wind eases the model keeps growing on Marshall (no snow, no crews in it) by more
  than a quarter.

The stopping term (compressor first, on the Camp and Tubbs tables in hand, before any model change):
- Input `ros`: the model's own spread rate where it reached a point, from the arrival times on the 300 m lattice
  (300 m over the largest arrival-time difference to a lattice neighbour the fire came from, in m/min).
- Term family `slow_edge(v)`: 1 where `ros` is under v, for v = 0.5, 1, 2, 5, 10 m/min, on table T2o. Meaning: a
  slowly moving edge goes out on its own or is held by whoever is there, and the model lets it creep on for
  hours. It needs no crew record, so it could be a rule in a forecast. Planted check first; A14's rules for a
  finding stand. Run: `fire_real.py --a16 --a18`, T2o only.
- Predicted: named on both fires with a positive sign (slow modelled edges are the overrun), best near 1 to 2
  m/min, and it takes over from `burn_duration`. If it transfers both ways it becomes a stopping rule proposal
  (an edge slower than v for N hours goes out), tested unchanged on Marshall and East Troublesome.

### A19 (25 Nov 2026, 10:10 AM ET): NASA FEDS outline times are half-day labels, not times

Found while setting up Marshall: the FEDS outline labelled 30 Dec 2021 12:00 already shows 19.85 km², but the
fire started at 18:08 UTC. FEDS `t` is 00:00 for a date's night satellite passes and 12:00 for its afternoon
passes, and the runner has read it as a clock time.
- From now on a FEDS outline's time is the last VIIRS pass over the fire in its half-day (from the fire's own
  detections file), written to a derived outline file with the original label kept and the rule noted in the
  data manifest. Where no pass time can be found the outline is not scored.
- Camp's past readings are affected and are corrected, not reinterpreted: its FEDS outlines were scored at 9.45 h
  and 21.45 h and are really about 18.5 h and about 30 h (outside the 24-hour window); the afternoon outline of
  8 Nov (about 6 h) was wrongly dropped. Every Camp score against a FEDS outline so far (A8 scores, A12, A13's
  x1.30 rerun, A17's table) compared the model with an outline mapped hours later, which flatters the model's
  area. Tubbs uses GeoMAC outlines and is not affected. The GeoMAC times stand.
- Camp is rescored with corrected times on the existing runs (same seeds, no new physics): the last outline in
  the window becomes the fit outline. Old and new scores are both kept in the findings. No rule or gate changes;
  the Camp window stays 24 hours.
- A18 note (25 Nov 2026, 10:45 AM ET, before any Marshall run). No source that could be opened gives a
  coordinate for either Marshall ignition (the paper's are in supporting text behind a bot check; the Sheriff's
  release of 8 Jun 2023 gives a street address for the first and a description for the second: "just south of the
  Marshall Mesa Trailhead"). The run is lit at one place: 200 m south of the trailhead's OpenStreetMap position,
  at 18:08 UTC, with a 150 m radius to cover the stated uncertainty and the "several 100s of meters" between the
  two starts. It is labelled in the fire's file as derived from a landmark description, not surveyed. The private
  address is not geocoded. If the paper's supporting text is opened later, the point is replaced and the run
  repeated, both kept.

### A20 (25 Nov 2026, 1:15 PM ET): the search on four fires

Seen before writing this: the area tables of Camp (rescored), Marshall and East Troublesome (in FINDINGS-FIRE and
the runs' result files): three fires overrun after the wind, East Troublesome is far too slow in its first night
(model 0.29 of the mapped area at 12 h). The new error tables have not been read.
- Tables: Camp from `camp_2018_E0_a19.npz` (corrected outline times; replaces the A14 Camp table from here on),
  Tubbs as before, `marshall_2021_E0.npz`, `east_troublesome_2020_E0.npz` (distance and line columns measured
  from the start outline's edge; points inside it left out). All E0 runs on the HRRR wind as analysed.
- Search: T2 (reach) and T2o (points the model burned), with every term of A14, A16 and A18 that all four fires
  have inputs for. Each fire's mean is removed as before.
- Hold-out: leave one fire out, four ways. "Transfers" now means the formula fitted on three fires beats the
  one-correction baseline on the fourth, and a finding needs it on at least three of the four folds with the
  other rules unchanged (bootstrap share 0.5, every block null beaten, planted check, noise twin naming nothing).
  Requiring three of four is set now because Marshall's table is small (230 points) and one fold may be noise.
- Predicted: on T2 the winner is led by a term that separates East Troublesome's misses (timber or canopy on the
  line, wind aloft) from the others' overruns, and it does not transfer to or from East Troublesome; on T2o the
  late group is still named in most draws and holds on at least three folds.

### A21 (25 Nov 2026, 4:30 PM ET): a search setting under which noise names nothing

Seen: every fire search since A14 has had its noise-only twin name terms, on every table. The cause is in the
accounting: the code length counts each 300 m lattice point as an independent reading, but fire errors come in
patches kilometres across, so a term that fits one patch is paid for as if it explained hundreds of readings.
- Fix, set on noise alone: the lattice is thinned to every s-th point in both directions (s = 1, 2, 3, 5, 10,
  that is 300 m to 3 km spacing) and, for each s, five noise-only twins (block-shuffled as in A14, seeds 0 to 4)
  are searched. The setting is the smallest s at which all five twins name nothing. The real errors are not
  read while s is chosen. If no s silences the twins, that is reported and no real search is run.
- The real search then runs once on the thinned tables of the four fires (A20's tables, T2 and T2o, the same
  terms, leave one fire out, three of four folds to transfer), with the planted checks repeated on the thinned
  tables. A planted term that can no longer be found at that s is reported as out of reach, and a real term in
  its group cannot be a finding or a null.
- Predicted: s is 5 or 10; at that spacing the late group is still named on T2o, and little else is.

### A22 (25 Nov 2026, 5:15 PM ET): the held-edge rule H2, a stopping rule that needs no crew record

Seen: the three overrun fires and their hourly weather as the runs used it (humidity never above 37 % in the
Tubbs, Camp and Marshall windows, so dead fuel stays far below its moisture of extinction and night recovery
cannot stop these modelled fires); A18's and A20's leads (slow and late ground is the wrong ground). A21's
calibrated search has not been read.
- Source for the numbers (opened): NWCG Fire Behavior Field Reference Guide, PMS 437, "Interpreting expected
  surface fire behavior": flame length 0 to 4 ft "Direct, Hand"; 4 to 8 ft "Direct, Equip"; 8 ft and more
  "Indirect". Nothing is fitted.
- Compressor first: the error tables gain `flame_arr`, the model's head-fire flame length (m) at each
  model-burned point in the hour it arrived. Term `held_edge(L)`: 1 where `flame_arr` is under L, L = 1.22 m and
  2.44 m (4 and 8 ft), on T2o at A21's thinning, four fires, leave one out. A planted check first.
- The rule H2(L) in the model: in any hour a cell whose head-fire flame length is under L does not carry fire
  (its spread rate is zero for that hour; it can burn in a later hour if the flame there rises). It stands for
  an edge weak enough to be worked directly, wherever people are fighting the fire, and it uses nothing a
  forecast would not have. It is on from the first minute. Embers can still light such a cell, as now.
- Test: Camp, Tubbs, Marshall and East Troublesome, E0 priors, HRRR wind as analysed, 3 seeds, H2(1.22) and
  H2(2.44), against the E0 runs in hand. Read on area ratio and overlap at every mapped time and A8.
- Rule, fixed now: H2(L) is kept as a candidate setting only if, against E0, the area ratio at the last mapped
  time moves toward 1 on each of Camp, Tubbs and Marshall, the overlap at each fire's first mapped time (or
  Tubbs's 5.5 h outside-share) is not worse by more than 0.02, and A8 improves on at least two of the three with
  none worse by more than 0.1. East Troublesome is reported and cannot veto, since its fault is the opposite
  one. If both L pass, the smaller is kept. A kept rule is still only a candidate: it goes to the freeze with
  the rest and is judged on the blind fires.
- Predicted: H2(1.22) trims Tubbs and Marshall but not enough (ratio at the end still above 1.4); H2(2.44)
  brings Marshall under 1.5 and Tubbs under 1.5, does little on Camp, and makes East Troublesome slightly worse.
  `held_edge(2.44)` is named on T2o with a positive sign.

### A23 (25 Nov 2026, 6:00 PM ET): why the timber fire does not run, as a term first

Seen: East Troublesome's area table (model 0.29 of mapped at 12 h), its flame lengths at arrival (median 0.71 m:
the model has a surface fire creeping under the canopy), and A21's surviving leads (timber on the line goes with
misses). Not seen: any crown-fire quantity at the missed points.
- Idea, from the model's own crown rule (Van Wagner's initiation intensity as in Scott and Reinhardt 2001,
  RMRS-RP-29 eq. 11, already in `firesim/crown.py`): the surface intensity needed to light the canopy rises
  steeply with foliar moisture, which the model fixes at 100 %. Beetle-killed lodgepole holds dead needles at a
  small fraction of that. At 10 % the threshold is about a ninth of its value at 100 %.
- New table columns (all four fires, every lattice point, so missed points have them too): `fli_max`, the
  largest head-fire surface intensity the model gives the point in any hour of the window (kW/m), and the
  canopy base height and bulk density there.
- Term family `dry_crown(m)`: 1 where there is canopy and `fli_max` exceeds the initiation intensity at foliar
  moisture m, for m = 10, 30, 60, 100 %. On T2 at A21's thinning, four fires, leave one out; planted check first.
- Predicted: named on T2 with a negative sign (ground that would crown with dry foliage is ground the model
  missed), best at 30 % or under, carried by East Troublesome, and so not transferring. If named, the lead is a
  dead-canopy map (the Forest Service's public insect and disease survey) feeding foliar moisture, proposed
  under its own amendment. If not named, the miss is not a crown-initiation threshold and the next terms are the
  wind aloft over the fire and spotting distance.

### A24 (26 Nov 2026, 10:05 AM ET): the held edge waits for the wind event to end (rule H3)

Seen: the A22 model runs and their findings (H2 trims Tubbs's late overrun but cuts Marshall's first three hours and
kills Camp at ignition), A22's term table (Tubbs's wrong ground is weak edge; Camp's is tall flame), and every E0
run's hourly area. Also seen, before writing this, because it is the rule's input and uses no fire record: the end
of the wind event from the HRRR wind each run is given (below). No H3 run, no A24 table.
- Idea: an edge weak enough to be worked directly is held only once the wind-driven run is over. During the run
  nobody holds anything (Marshall's grass run, Camp's first morning); afterwards crews work the weak edges, which
  is what Tubbs's late overrun looks like. "Over" comes from forecast-available weather, never from the fire.
- The cut (FireSim `scripts/wind_event.py`): A17's rule applied to the HRRR 20-ft wind the run uses (as analysed,
  gust share 0), averaged over the run's box each hour; its trailing 3-hour running mean; the cut is the first hour
  after that mean's peak from which it stays under half the peak to the end of the window, else the window's end.
  Computed now: Marshall hour 6 of 14 (peak 12.5 m/s at hour 2); Tubbs hour 17 of 44 (peak 7.3 at hour 4); East
  Troublesome hour 27 of 43 (peak 8.5 at hour 0, from the start outline; a second event peaks at hour 22); Camp
  never (peak 6.6 at hour 4, still 3.6 at hour 23), so the cut is the window's end.
- Rule H3(L): A22's H2(L) in hours from the cut on, and never in the ignition hour. Nothing is fitted; L = 1.22 m
  and 2.44 m as in A22.
- Compressor first. The error tables are rebuilt from the same E0 runs (`*_E0_a24.npz`), adding `u10_marr` (the
  HRRR box 10 m wind in the hour the model reached the point), `u700` (`_to`, `_all`: 700 hPa wind, for A25) and
  the cut hour in the table's meta. Term `held_after_event(L)`: 1 where `flame_arr` is under L and the model
  reached the point in or after the cut hour. On T2o at A21's thinning, four fires, leave one out, planted check
  first. Camp's column is all zero by construction.
- Test in the model: H3(1.22) and H3(2.44) on Marshall, Tubbs and East Troublesome, E0 priors, HRRR as analysed,
  3 seeds (Tubbs 2), the same reports as A22. Camp is not run: with no cut in its window H3 is E0 there, and its
  E0 scores stand for H3 in the rule.
- Rule, fixed now: A22's rule unchanged (Camp counted with its E0 scores). H3(L) is kept as a candidate only if,
  against E0, the area ratio at the last mapped time moves toward 1 on each of Camp, Tubbs and Marshall, the
  first mapped time's overlap (Tubbs: the 5.5 h outside-share) is not worse by more than 0.02, and A8 improves on
  at least two of the three with none worse by more than 0.1. Camp cannot move, so H3 is not kept under this rule
  as written; that is said now, and the runs are read and reported against it all the same. A rule that also
  moves Camp needs the opposite fault fixed there (A25's crown rate, or a stopping rule for tall flame) and is a
  later amendment.
- Predicted: on Marshall, H3 leaves the first 6 hours as E0 (overlap 0.461 at 2.95 h unchanged) and ends with a
  ratio between 1.0 and 1.5 (E0 is at 24 km² at the cut, against 25.3 mapped). On Tubbs, E0 already has 176 km²
  at the cut, above every mapped area (108 to 125), so H3 cannot bring the end ratio under 1.4; it lands between
  1.4 and 1.7, with the 5.5 to 16.8 h passes unchanged. East Troublesome changes little before 27 h and is reported
  only. `held_after_event(1.22)` is named on T2o with a positive sign, carried by Tubbs.

### A25 (26 Nov 2026, 10:40 AM ET): the crown fire rate, as a term first and then as a model setting

Seen: A23's class table (East Troublesome's missed share is about 0.8 even in cells the model already crowns, so
the miss is in how fast crown fire runs once it starts, not whether it starts); East Troublesome's E0 weather as
the runs used it (1-h dead fuel 3.9 to 6 % over the first 16 hours, humidity 15 to 28 %); a preview of the Cruz
rate below on the A23 tables (median active rate with the window-mean wind and the tables' moisture: Camp 60,
Tubbs 34, Marshall 87, East Troublesome 21 m/min). A24 (the device's run-phase held edge) is separate and not read.
- Source (opened 26 Nov): Cruz, Alexander and Wakimoto 2005, "Development and testing of models for predicting
  crown fire rate of spread in conifer forest stands", Can. J. For. Res. 35: 1626-1639. Active rate eq. 3,
  CROS_A = 11.02 U10^0.90 CBD^0.19 exp(-0.17 EFFM) (m/min; U10 the 10 m open wind in km/h, CBD kg/m3, EFFM the
  1-h dead fuel moisture in %); criterion for active crowning eqs. 1-2, CAC = CROS_A / (3.0 / CBD); passive rate
  eq. 4, CROS_P = CROS_A exp(-CAC). Fitted on 5 to 32 km/h, CBD 0.12 to 0.48, EFFM 7 to 12 %, level ground;
  "not applicable for zero wind speed". The PDF's equation text is garbled in extraction; the form is checked
  against the paper's own worked numbers (137 m/min at 50 km/h, CBD 0.2, EFFM 4; within 3 %). The model now
  uses Rothermel 1991 (3.34 x fuel model 10 at 40 % of the open wind) with Scott and Reinhardt's crown fraction.
- Part 1, compressor first. Term `cruz_crown`: b · [canopy] · ln(CROS / 1 m/min), CROS = CROS_A where CAC >= 1
  and CROS_P otherwise, from each point's own window-mean HRRR 10 m wind, its LANDFIRE CBD, and the fire's
  window-mean 1-h moisture from the run's weather (not the tables' `moist`, which averages the three dead
  classes). Term `cruz_active` (family over CAC 0.5, 1, 2): [CAC >= c]. Group "crownrate". T2 and T2o, A21's
  thinning, four fires, leave one out, planted check first.
- Predicted: not named on T2. In the window means East Troublesome has the lowest Cruz rate of the four, so the
  term cannot carry its miss; if anything it is named with a positive sign on T2o through Camp (fast crown
  ground the model overran). That would say the formula's inputs, not the formula, are where East Troublesome's
  miss lives.
- Part 2, the model setting C1 (pre-registered now; it runs whatever part 1 says, because it is a published
  alternative and not a fit): in each hour and canopy cell the crown rate is Cruz's instead of Rothermel 1991.
  Crown initiation stays Van Wagner's; once a cell torches, it is active at CROS_A when CAC >= 1 and passive at
  the larger of the surface rate and CROS_P otherwise. Intensity keeps the Scott and Reinhardt canopy fraction
  (cfb) for its canopy load, so flame and ember behaviour change only through the rate. Inputs out of Cruz's
  fitted range are run as they are and counted (share of torching cell-hours out of range), a label, not a switch.
  Runs: the four fires, E0 priors, HRRR as analysed, 3 seeds (Tubbs 2), CPU on THE-COW after InSAR and wind.
- Rule, fixed now: C1 is kept as a candidate only if, against E0, East Troublesome's area ratio moves toward 1
  at every mapped time and its A8 improves, and on Camp, Tubbs and Marshall A8 is not worse by more than 0.1 and
  the area ratio at the last mapped time does not move away from 1 by more than 0.1. If East Troublesome passes
  and the others fail, C1 is not kept alone, and is re-tested only together with a stopping rule that passed its
  own test (A24 or later), under a new amendment.
- Predicted: East Troublesome's ratio at 12.3 h rises from 0.29 to between 0.4 and 0.7; Camp overruns more
  (last ratio above 1.33), so C1 alone fails the rule.
- A25 note (26 Nov, before part 1 ran): the tables' `moist` is already the window-mean 1-h moisture (checked
  against the runs' weather: Camp 3.79, Tubbs 4.77, Marshall 5.06, East Troublesome 7.42 %, the last pulled up by
  night recovery to 14 %), not an average of three classes as written above. Part 1 uses it as it is.
- A25 note 2 (27 Nov 2026, 11:45 AM ET, before any C1 result was read): East Troublesome under C1 runs far slower
  than E0 (seed 0 at hour 10 of 43 after 29 minutes, 34,000 spot fires), so under E0's 115-minute cap it stops
  inside seed 0 at about hour 20 to 25. It is read as it stands: seed 0 only, scored at the mapped outlines inside
  what it reached (12.3 h; 23.7 h only if reached), the rest marked "not reached", not guessed. The rule's
  East Troublesome clause is judged only on the outlines reached, and that is said beside the verdict. A full
  window (all three outlines, three seeds) is a longer run that needs Kyle's go, and would be read under this
  same rule. Camp, Tubbs and Marshall run as written.

### A26 (28 Nov 2026, 9:55 AM ET): the crown rate in conifer timber only, held to its fitted range (C2), alone and with H3

Seen: every A24 and A25 result (H3 not kept, Camp cannot move; C1 not kept: East Troublesome runs at the right pace
for 12 hours, then everything overruns, with 99.5 to 100 % of C1's torching cell-hours outside Cruz's fitted range,
mostly 1-h moisture under 7 % and CBD under 0.12). Also seen, as inputs only: the share of canopy cells in the
conifer timber models below (East Troublesome 0.92, Tubbs 0.79, Marshall 0.65, Camp 0.59; broadleaf litter 0.00,
0.10, 0.10, 0.22). No C2 run, no A26 table. Kyle, 28 Nov: "go for it :)" (to this step).
- Where (the coordinator's brief, 28 Nov): the Cruz rate only in canopy cells whose LANDFIRE FBFM40 code (the run's
  own fuel grid; no new data, EVT is not on disk) is a conifer timber model in Scott and Burgan 2005 (RMRS-GTR-153,
  opened, pp. 50-64): TL1 "Low Load Compact Conifer Litter", TL3 "Moderate Load Conifer Litter", TL5 "High Load
  Conifer Litter", TL8 "Long-Needle Litter" and TU4 "Dwarf Conifer With Understory" say conifer in their names;
  TU1, TU2, TU3, TU5, TL4 "Small downed logs" and TL7 "Large Downed Logs" are timber types whose names say neither,
  included as briefed. Left out: TL2, TL6 and TL9 ("... Broadleaf Litter") and every grass, shrub or grass-shrub
  model under canopy, where the crown rate stays Rothermel 1991 as in E0. The TU group is wide: at Tubbs it covers
  much of the oak woodland, so this mask removes little there; that is a limit stated now.
- How (setting C2): Cruz et al. 2005 eq. 3 with its inputs held at the edges of the range it was fitted on: U10 5 to
  32 km/h, EFFM (the model's 1-h moisture) 7 to 12 %, CBD 0.12 to 0.48 inside the rate. CAC (eqs. 1-2) uses the
  held rate and the cell's own CBD; eq. 4 for passive fire as in C1. Initiation stays Van Wagner's. Code: FireSim
  `--crown-rate cruz05c` (`firesim/landscape.py`, tests in `tests/test_crown_cruz.py`).
- Compressor first: the error tables gain `fbfm` (`*_E0_a26.npz`, same E0 runs). Term `cruz_conifer_held`: [conifer
  timber and canopy] · ln CROS with the held inputs (window-mean wind and moisture, as A25's term). T2 and T2o,
  A21's thinning, four fires, leave one out, planted check first. Predicted: not named, for A25's reason (window
  means), so the model runs decide.
- Runs (each E0's command line plus the setting; 115-minute cap; a cap inside seed 0 is read on the partial result
  and the outlines it reached): East Troublesome C2 and C2+H3(2.44); Tubbs C2+H3(2.44) and C2; Marshall C2+H3(2.44)
  and C2; Camp C2 (Camp has no wind-event cut, so C2+H3 is C2 there and is not run twice).
- Rule, fixed now, for the candidate C2+H3(2.44): kept only if, against E0, on every fire the area ratio at the last
  mapped time moves toward 1 or does not move away by more than 0.1, East Troublesome's ratio moves toward 1 at
  every mapped time, the first mapped time's overlap is not worse by more than 0.02 (Tubbs: the 5.5 h
  outside-share not higher by more than 0.02), and A8 improves on at least two fires with none worse by more than
  0.1. C2 alone is read under A25's rule. A kept candidate goes to the freeze with the rest.
- Predicted: East Troublesome C2's ratio at 12.3 h is 0.5 to 0.9 (between E0's 0.29 and C1's 1.19: holding the
  moisture at 7 % cuts the rate by about 40 %), with overlap above E0's 0.27; Camp C2 still overruns (last ratio
  2 to 4); Tubbs C2+H3 3 to 6 at 43 h; Marshall C2+H3 within 0.1 of H3(2.44)'s 0.96. So the candidate is predicted
  **not** kept, failing on Camp and Tubbs. Spot fires stay several times E0's wherever C2 crowns, which, if so,
  points to the coordinator's other lead (the ember source tied to the crown fraction), under its own amendment.

### A27 (28 Nov 2026, 3:10 PM ET): embers counted by the fuel a cell burns, not by its crown rate (E1), on C2+H3(2.44)

Seen: every A26 result and the coordinator's verdict (C2+H3(2.44) not kept, on Camp's last ratio 3.17 and on Marshall's
first-time overlap 0.461 to 0.415). Also seen, as inputs only, on the A26 runs' own fields (no A27 run): the share of
scored points where the model crowned in the hour it arrived (Camp C2 0.48, East Troublesome C2+H3 0.27, Tubbs C2+H3
0.40, Marshall C2+H3 0.007) and, there, fli / fli_ember (below): median 19, 19, 13 (10th to 90th percentile about 4 to 34).
- What sets ember numbers now (FireSim `firesim/embers.py`, read in full): each solver cell, once, in the step it burns,
  throws Poisson(gen · I · A) effective embers, I the cell's fireline intensity in MW/m (none under fli_min = 500 kW/m),
  A the cell area, gen = 2e-5 per m2 per MW/m (an uncalibrated prior, never sourced). Throw distance is lognormal with
  median d_med · (I / 10)^0.4 · (u / 10); each landing on unburned fuel lights with p_ign = 0.3. In a torching cell
  `firesim/landscape.py` sets I = (H_surface + CFL · H · CFB) · R_final / 60, so under C2 the count grows with the Cruz
  rate R_final as well as with the canopy fuel burned: a crowning cell throws R_final / R_surface times what the same
  fuel would at the surface rate (the 13 to 19 above). That is where C2's 2 to 20 times E0's spot fires come from.
- Source (opened, CC BY 4.0): Thompson, Yip, Koo, Linn, Marshall, Refai and Schroeder 2022, "Quantifying firebrand
  production and transport using the acoustic analysis of in-fire cameras", Fire Technology 58: 1617-1638
  (doi 10.1007/s10694-021-01194-y), an experimental boreal spruce crown fire (head fire intensity about 43,000 kW/m).
  They give production as a number per mass of fuel consumed, "the rate of firebrand production per unit of consumed
  canopy biomass" (sec. 2.3): 59 per kg of canopy fine fuel averaged over the source area, 643 per kg at the peak
  shower. Their discussion also notes an "expected non-linear increase in firebrand production and travel with
  increasing fireline intensity" from other studies, which is a limit stated now: they measured one fire.
- Setting E1 (`--ember-source fuel`): the count is set by the fuel the cell consumes, per Thompson et al.: in a torching
  cell I_n = (H_surface + CFL · H · CFB) · R_surface / 60, the same fuel at the surface rate; everywhere else I_n = I.
  So surface cells throw exactly what they do in E0, and a crowning cell throws in proportion to (surface + canopy
  fuel burned), as the per-kg relation says, without the extra R_final / R_surface. Throw distance still uses I. No
  new constant; gen, fli_min, p_ign stay E0's priors (their 59 or 643 per kg are not used as numbers: our embers are
  "effective" ones, and which share of firebrands can light fuel is not in the paper). The held edge zeroes I_n as I.
- Compressor first: tables from the A26 runs the setting changes (ET, Tubbs, Marshall C2+H3(2.44); Camp C2), suffix
  `_a27`, with `t12_ember_xs`: ln(I / I_n) in the cell's model arrival hour (0 where it did not crown), summed upwind
  along the window-mean wind with weight e^(-x/L), L = 100, 300, 1000, 3000 m, as the `ember` column. Term
  `ember_rate_excess` = b · that sum (knots over L). T2o and T2, A21's thinning, four fires, leave one out, planted check
  first. Predicted: named on T2o with b > 0 (too far where the crown rate inflated the embers upwind), not transferring
  to Marshall (almost no crowning there).
- Runs (C2+H3(2.44)'s command line plus `--ember-source fuel`; 115-minute cap; partial results): East Troublesome,
  Tubbs, Marshall C2+H3(2.44)+E1; Camp C2+E1 (no wind-event cut).
- Rule, fixed now, same shape as A26's, against E0: kept only if on every fire the area ratio at the last mapped time
  moves toward 1 or does not move away by more than 0.1, East Troublesome's ratio moves toward 1 at every mapped time,
  the first mapped time's overlap is not worse by more than 0.02 on every fire (Marshall: E0 0.461; Tubbs: the 5.5 h
  outside-share not higher by more than 0.02), and A8 improves on at least two fires with none worse by more than 0.1.
  Also read, not for the rule: each fire against its own A26 run (what E1 alone does).
- Predicted: embers in crowning cells fall by about the medians above; spot fires on Camp and East Troublesome fall to
  0.5 to 1.5 times E0's. Camp's last ratio 1.8 to 2.8 (down from 3.17, still more than 0.1 above E0's 1.33: the C2 rate
  itself still runs fast in Camp's dry conifer); East Troublesome 0.8 to 1.05 at 36.8 h (some of C2's gain was spotting),
  first-time overlap within 0.03 of 0.42; Tubbs 1.5 to 1.7 at 43 h; Marshall within 0.02 of C2+H3 on every number, so its
  first-time overlap stays about 0.415. So **not kept**, failing on Marshall's first-time overlap (C2's, untouched by E1)
  and on Camp's last ratio and A8.

### A28 (28 Nov 2026, 4:35 PM ET): embers counted by the fuel mass a cell burns, with no rate in the count (E2), on C2+H3(2.44)

Seen: every A27 result and its verdict (not kept, on Camp only; East Troublesome back to 0.38 at 36.8 h; FINDINGS-FIRE A27).
- What A27's E1 still does (FireSim `firesim/landscape.py` lines 131-134, read): I_n = (H_surface + CFL · H · CFB) · R_surface / 60,
  so the count still scales with the **surface** spread rate R_surface. Thompson et al. 2022 (A27's source, opened) give
  production per kg of fuel consumed, with no rate in it. Under E1 a timber cell (slow litter surface rate, heavy canopy)
  throws few embers however much canopy it burns, and a shrub or grass cell (fast surface rate) throws many. That is the
  direction of both remaining misses: East Troublesome's timber under-spots, Camp's dry shrub and timber-understory
  over-spots.
- Setting E2 (`--ember-source mass`): I_n = (H_surface + CFL · H · CFB · torch) · R_ref / 60, the heat per unit area the
  cell releases (its fuel mass consumed times H) at one fixed reference rate R_ref for every cell. So the count per burned
  cell is proportional to the fuel mass it consumes, as the per-kg relation says. The fli_min gate (no embers under
  500 kW/m) stays on the cell's actual intensity I, and throw distance still uses I, as in E0 and E1. gen, p_ign and the
  throw constants stay E0's priors.
- R_ref, fixed by rule before any E2 run and written below this amendment as a dated line: the median surface rate
  R_surface over all burned cell-hours with I >= 500 kW/m in the four fires' E0 runs, each fire weighted equally. It is
  a model quantity, not fitted to any observation; it makes a median surface cell throw what it throws in E0.
- Compressor first: tables from the four A27 runs (suffix `_a28`) with `t12_ember_mass`: ln(I_n,E2 / I_n,E1) in the
  cell's model arrival hour (0 under fli_min), summed upwind along the window-mean wind with weight e^(-x/L), L = 100,
  300, 1000, 3000 m. Term `ember_mass_gap` = b · that sum (knots over L). T2 and T2o, A21's thinning, four fires, leave
  one out, planted check first. Predicted: named on T2 with b < 0 (the model falls short where E2 would add embers
  upwind, which is East Troublesome's timber) and b's sign holding on Camp (fewer embers there under E2); transfer not
  expected (Marshall).
- Runs (A27's command lines with `--ember-source mass`; 115-minute cap; partial results): East Troublesome, Tubbs,
  Marshall C2+H3(2.44)+E2; Camp C2+E2.
- Rule, fixed now, the same as A27's against E0: kept only if on every fire the area ratio at the last mapped time
  moves toward 1 or does not move away by more than 0.1, East Troublesome's ratio moves toward 1 at every mapped time,
  the first mapped time's overlap is not worse by more than 0.02 on every fire (Marshall E0 0.461; Tubbs's 5.5 h
  outside-share not higher by more than 0.02), and A8 improves on at least two fires with none worse by more than 0.1.
  Also read, not for the rule: each fire against its A27 run (what E2 does beyond E1).
- Predicted: East Troublesome spot fires 3 to 10 times its A27 run and its 36.8 h ratio 0.5 to 0.9; Camp's last ratio
  1.5 to 1.9; Tubbs 1.3 to 1.6; Marshall's grass runs fast at the surface, so its embers fall below E1's and its end
  ratio lands 0.7 to 1.0, with a risk to its house count (most Marshall losses were ember-lit). So most likely **not
  kept** again, on Camp's last ratio (above 1.43). If Camp passes, the rule decides on Marshall.
- A28 R_ref, fixed 28 Nov 2026 4:22 PM ET (21:22Z) before any E2 run: 10.55 m/min; per-fire medians Camp 3.51 / Tubbs 4.08 / Marshall 21.90 / East Troublesome 4.22 (cell-hours with I >= 500 kW/m, each seed in its arrival hour inside the run window; Tubbs E0 kept one arrival seed; FireSim results/a28_r_ref.json). The pooled median sits well above three fires' own medians because Marshall's grass rates are high and the timber fires' distributions are wide: under E2 a median surface cell in Camp, Tubbs or East Troublesome throws about 2.5 to 3 times its E0 count, and a median Marshall cell about half.

### A29 (28 Nov 2026, 6:05 PM ET): compressor only, what separates Camp's canopy overrun from East Troublesome's timber miss under C2+H3+E1

Seen: every A28 result and verdict; the A27-table searches (gzfire 0f54de0) pooled and per fire (Camp alone: T2o canopy
cover b = +2.65, 0.55 bits per reading; T2 wind speed, wind aloft, canopy cover, backing spread. East Troublesome alone:
T2 wind speed, wind aloft, distance, shrub, slope run; T2o wind run, ember. Tubbs alone: calm share on T2, nothing on
T2o); the cruz_range files (1-h moisture under 7 % in 95 to 100 % of torching cell-hours on every fire; canopy bulk
density under 0.12 in 45 % of Camp's and 90 % of East Troublesome's).
No model run and no gate change in this amendment: a search for terms that differ in sign or size between Camp and
East Troublesome, so the next model amendment targets the right physics.
- New columns on the A27-run tables (suffix `_a29`), all at each point in the model's arrival hour: `t12_c2` (1 where the
  C2 rate set the cell's spread, else 0), `t12_cbd_lift` = ln(rate at the held CBD / rate at the real CBD) under C2 (the
  0.19 power, so ln(max(cbd, 0.12) / cbd) · 0.19, 0 outside C2), `t12_night` (1 between local sunset and sunrise),
  `t12_u850_ratio` = ln(U850 / U10) in that hour.
- Terms: `c2_canopy` = b · canopy cover · t12_c2 (C2's rate too fast or slow under closed canopy), `cbd_lift` = b · t12_cbd_lift
  (the held CBD floor speeds thin stands), `night_aloft` = b · t12_night · t12_u850_ratio (wind aloft that HRRR's 10 m wind
  does not bring down at night). Each gets a planted check first.
- Searches: T2 and T2o, A21's thinning, each fire alone and pooled with leave one out, as in A27 and A28.
- Predicted: Camp alone names `c2_canopy` with the canopy-cover sign seen (overrun), not `cbd_lift`; East Troublesome alone
  names `night_aloft` (too slow where strong wind aloft sits over a night hour) and not `c2_canopy`; pooled, nothing
  transfers. If both come true, A30 tests C2 limited by canopy cover on Camp's side and a night mixing-down wind on East
  Troublesome's side, each against the fixed four-fire rule.

### A30 (28 Nov 2026, 6:25 PM ET): R91 crown rate with H3(2.44) and E1 (no C2)

Seen: every A29 result (FINDINGS-FIRE A29) and all earlier runs, including A24's H3(2.44) on R91 with E0 embers.
- Setting M3+H3(2.44)+E1: FireSim's default crown rate (`--crown-rate r91`), `--hold-after-event` at 2.44 m as in A24,
  `--ember-source fuel` (under R91, E1 counts a torching cell's embers at the surface rate R_surface instead of
  R_final). No new constant.
- Compressor step: none new; A29's search on the C2 tables is the evidence for dropping C2 (lead 1 there).
- Runs (A24's H3 command lines plus `--ember-source fuel`; Camp with no wind-event cut, so R91+E1; 3 seeds, Tubbs 2;
  115-minute cap, partial results).
- Rule, fixed now, the same as A27 and A28 against E0: kept only if on every fire the area ratio at the last mapped time
  moves toward 1 or does not move away by more than 0.1, East Troublesome's ratio moves toward 1 at every mapped time,
  the first mapped time's overlap is not worse by more than 0.02 on every fire (Marshall E0 0.461; Tubbs's 5.5 h
  outside-share not higher by more than 0.02), and A8 improves on at least two fires with none worse by more than 0.1.
- Predicted: Camp 1.05 to 1.30 at 20.08 h (fewer crown embers than E0), A8 within 0.1 of 3.02 or better; Marshall within
  0.05 of A24's H3(2.44) figures (few torching cells); Tubbs 1.0 to 1.4; East Troublesome 0.30 to 0.36 at 36.8 h, at or
  below E0. So **not kept**, on East Troublesome's every-time clause, while being the best of the C2-free settings on the
  other three; that would leave East Troublesome's far reach as the one open fault before the freeze.

### A31 (29 Nov 2026, 10:20 AM ET): E0 embers during the wind event, E1 after it (E3), on R91+H3(2.44); and a long-reach ember search on East Troublesome

Seen: every A30 result (FINDINGS-FIRE A30): E1 right late, too weak in the first hours (Camp 0.07 at 3.35 h, Marshall
first overlap 0.423); East Troublesome 0.32.
- Setting E3 (`--ember-source fuel-after-event`): E0's count (by I) before the run's own wind-event cut hour (A24's
  rule, `scripts/wind_event.py`), E1's count (by I_n) from that hour on. The same cut H3 already uses; no new constant.
  Camp has no cut inside its window, so Camp runs E0 embers throughout (R91+E0, which is E0).
- Runs: Marshall, Tubbs, East Troublesome R91+H3(2.44)+E3 (A30's command lines with the new ember source). Camp is E0
  under this setting and is not re-run; E0's figures stand for it.
- Rule, fixed now, the same as A27 to A30 against E0.
- Predicted: Marshall first overlap within 0.01 of 0.461 and end ratio 0.95 to 1.10; Tubbs 5.5 h outside-share within
  0.02 of 0.18 and 42.98 h ratio 1.1 to 1.5; Camp unchanged (passes its clauses by standing still); East Troublesome at or
  just below E0 (0.33 to 0.36 at 36.8 h). So **not kept**, on East Troublesome alone, which would leave M3+H3(2.44)+E3 the
  candidate on three fires with East Troublesome's far reach the one open fault.
- Compressor, East Troublesome's far reach (no run): A30's East Troublesome tables rebuilt with the ember column at
  L = 1, 3, 6, 10 km (`t12_ember_far`: canopy upwind along the window-mean wind, weight e^(-x/L), as `ember`) and the
  canopy column replaced by the **crowning** share upwind in the run (`t12_crown_far`, cells the model torched, same
  weights). Terms `ember_far` and `crown_far` (knots over L), planted check first, East Troublesome alone and pooled, T2
  and T2o. Predicted: `crown_far` named on East Troublesome's T2 with b < 0 (misses downwind of kilometres of modelled
  crowning: the embers do not reach), at L of 3 km or more; nothing transfers.

### A32 (29 Nov 2026, 12:10 PM ET): beetle-killed lodgepole in East Troublesome's fuels (F1), compressor first

Seen: A31's findings; the input checks (FireSim 34a73ca, 8bd9b30): FireSim reads LANDFIRE LF2016 fuels, which carry no
insect disturbance for this box; the USFS Insect and Disease Detection Survey (public domain, R2 all-years file) maps
74 % of East Troublesome's run growth and 90 % of its lodgepole as mountain pine beetle mortality between 2000 and 2020,
72 % first hit in 2003 to 2007, peak 2006; hit and unhit lodgepole carry identical LF2016 fuels (80 % TL3, CBD 0.08,
CBH 1.0 m, CC 45 %). Controls: mountain pine beetle 1.6 % of Camp, 0 % of Tubbs and Marshall.
- Compressor first (no run): on the four A30 tables add `t12_mpb_tpa` (ADS dead trees per acre summed over 2000 to the
  fire year at the point) and `t12_mpb_up` (the same, upwind along the window-mean wind with weight e^(-x/L), L = 300,
  1000, 3000 m). Terms `beetle_here` = b · ln(1 + tpa) and `beetle_up` (knots over L). These come from survey data, not
  from the run, so they are not circular. Planted check first; T2 and T2o, East Troublesome alone and pooled.
  Predicted: `beetle_here` or `beetle_up` named on East Troublesome's T2 with b < 0 (the model misses where the beetle
  killed most); not on the other fires (almost no beetle there).
- Setting F1 (`--fuel-disturbance ads`), defined only by published rules: LANDFIRE's own fuel rules for insect and
  disease disturbance (the "disturbance fuel rules" LANDFIRE applies in its fuel products: a fuel model and canopy
  multipliers by existing vegetation type, disturbance severity and time since disturbance), applied to cells the ADS
  maps as mountain pine beetle mortality. Before any F1 run the run session opens those rules, cites the document and
  version, and appends under this amendment one dated line giving the rule rows used for lodgepole and spruce-fir.
  Fixed now: severity from ADS dead trees per acre summed to the fire year, under 5 low, 5 to 20 moderate, 20 or more
  high; time since disturbance from the cell's peak ADS year to the fire year, put in LANDFIRE's oldest time class
  where it exceeds the rules' range (and said so beside the result). No value is tuned to a fire.
- Runs: East Troublesome R91+H3(2.44)+E3 (A31's command line) with F1; the other three fires are re-run only if F1
  changes more than 0.5 % of their burnable cells (expected not).
- Rule, fixed now, the same as A27 to A31 against E0, applied to M3+H3(2.44)+E3+F1.
- Predicted: East Troublesome's 36.8 h ratio 0.45 to 0.8 (the grey-stage surface fuel runs faster; how much depends on
  the rules' fuel model), its first-time overlap within 0.02; the other three fires as A31. If East Troublesome moves
  toward 1 at every time, **kept**, and M3+H3(2.44)+E3+F1 becomes the candidate for the freeze; otherwise not kept, and
  the reason (rule rows, crown or surface) decides the next step.
- Rules opened (29 Nov 2026, 12:17 PM ET, run session, before any F1 run): LANDFIRE Fuel Rulesets Database for LF 2016 Remap (LF 2.0.0), https://landfire.gov/fuel/fuel_rulesets_db, file https://landfire.gov/data-downloads/zip/Fuel_Rulesets_Database_2016.zip, Access database `Master_Fuel_Models_Disturbance_Transition_Remap_Updated_3-22-2022.mdb`, table `Master_Rulesets` (accessed 29 Nov 2026; US Government public domain); codes 5SN = insects and disease, S severity 1 low / 2 moderate / 3 high, N time since disturbance 1 (<=1 yr) / 2 (<=5 yr) / 3 (>5 to 10 yr, the oldest class); cover classes EVC 101-109 (tree 10-100 %), height EVH 603 (0.1-5 m) to 651. Map zone 28, EVT_FUEL rows (brackets = EVC / EVH range; every canopy field 9999, i.e. the rules set no canopy value and F1 keeps the cell's CC, CH, CBH, CBD; the database's `Master_CMB` table gives the same CBD 0.08 for the few disturbed lodgepole combinations it holds): **lodgepole 2050 (EVT 7050)** undisturbed [101-109/603] GS2, [101/607-647] GS2, [102-105/607-615] TL3, [102-105/619] TU5, [106-109/607-647] TU5; 512 TU5 [101 or 603], TL5 [102-109, >=607]; 513 TU1 [101, 603, 106-109], TL3 [102-105]; 522 and 532 SH2 [101, 603], TL8 [102-109]; 523 TU1 [101, 603, 106-109], GS1 [102-105]; 533 GS1 everywhere. **Spruce-fir dry-mesic 2055 (EVT 7055)** undisturbed [603] GS2, [101-103] TL3, [104] TU1, [105-109] TU5; 512 TL5 [101-103], TU5 else; 513 TL3 [101-103], TU1 [603, 104], TU5 [105-109]; 522 and 532 SH2 [603], TL8 [101-103], TU5 [104], SH7 [105-109]; 523 GS1 [101-103], TU1 [603, 104], TU5 [105-109]; 533 GS1 [603, 104], GS2 [101-103, 105-109]. **Spruce-fir mesic-wet 2056 (EVT 7056)** GS1 [101-102, 603], TL1 [103-109] for every code. Zone 28 has no x11 (<=1 yr) insect rows for these types. EVT in ET's box (LF2016): 7050 lodgepole 28 %, 7055 spruce-fir 25 %, 7011 aspen 6 %, 7126 montane sagebrush 6 %, 7054 ponderosa 3 %, 7080 big sagebrush 3 %; in the ADS-mapped cells 7050 48 %, 7055 28 %, 7011 8.5 %, 7054 3.5 %, 7051 2.7 %. Other types and zones (3, 5, 6, 33) take their own rows from the same table; a cell with no matching rule keeps its fuel (counted). Expected direction, said now: in zone 28 the moderate and high 6-10-year rows turn lodgepole TL3/TU5 into TU1, GS1 or TL8 with canopy unchanged, which is not the faster grey-stage surface fuel the prediction above assumed; the result is scored by the rule as written.

### A33 (29 Nov 2026, 2:05 PM ET): confirm candidate M4 on 8 seeds before the freeze

Seen: A32's result (M4 = M3+H3(2.44)+E3+F1 kept on 3 seeds, Tubbs 2, Marshall not re-run with F1).
- Runs: M4 on all four fires (Marshall now with F1), seeds 0 to 7. Any run expected over 115 minutes is split into two
  runs of four seeds each (seeds 0-3 and 4-7), scored together.
- Rule, fixed now: M4 is confirmed if A32's rule against E0 still passes when every M4 score is the 8-seed figure (E0
  stays at its recorded seeds). Also reported, not for the rule: each score's spread over seeds (min, median, max) and the
  share of seeds that alone would pass.
- Predicted: confirmed; East Troublesome 0.48 to 0.56 at 36.8 h; Camp within 0.03 of 1.38; Marshall within 0.03 of 0.96;
  Tubbs 1.3 to 1.5.
- If confirmed, the next step writes `physics/fire/FREEZE.json` (FireSim commit, flags, priors, the four calibration
  scores and the A8 baselines) and only then opens the sealed blind fires under their own registration.

### A34 (29 Nov 2026, 3:40 PM ET): fair baselines on 8 seeds, then the freeze

Seen: A33's result (M4 confirmed, E0 on 3 seeds against M4 on 8).
- Runs: E0 on all four fires, seeds 0 to 7 (split 4 + 4 where needed), scored exactly as M4.
- Baselines on the same scores, no model: (a) "no fire spread" (only the start outline or ignition cell burned; houses
  0.005); (b) "climatology" houses: every house in the scored box lit with the fire's own observed loss share (a constant
  probability); (c) for area, a circle of the observed final area centred on the ignition, grown linearly in time. These
  are reference rows, not gates.
- Reported, not for any rule: M4 against E0 at equal seeds on every score. If M4's A8 is worse than E0's on equal seeds on
  any fire, that is written beside A33's verdict, which stands.
- Then `physics/fire/FREEZE.json`: FireSim commit, every flag and prior of M4, the input products and versions (LF2016,
  ADS R2/R5 file dates, HRRR), the four calibration scores at 8 seeds, the E0 8-seed scores, the baselines, and this
  amendment's id. Nothing in it changes after it is pushed. The sealed blind fires are opened only after it exists, under
  their own registration (BLIND-FIRE protocol, written before any blind data is read).

### A35 (29 Nov 2026, 11:35 PM ET): calibrate the house part of M4 on the four calibration fires (owner's choice)

Seen: A34's equal-seed table and FreeZE draft (not committed); FireSim 99a625b results/a34/houses_calibration: M4's house
probabilities pile at 0 and 1; of houses inside the mapped final perimeter only 55 % (Marshall), 73 % (Tubbs), 51 % (East
Troublesome) and 79 % (Camp) were lost, but the model has no survival once fire reaches a house; Brier skill against the
constant-rate reference +0.15, -0.37, -0.17, +0.06; a leave-one-fire-out linear shrink brings the house part to 0.83,
1.06, 1.02, 1.21. Owner's decision (Kyle, 30 Nov 2026, decision card): "Calibrate houses first" before the blind fires.
- Compressor first (no run): on T3 (house blocks) of the four M4 8-seed runs, terms for loss given arrival: building
  density within 100 m (`bld100`), canopy cover within 30 m of the house, the model's flame length and ember count at the
  house in its arrival hour, and distance to the nearest unburnable wildland edge. Planted check first; pooled and each
  fire alone; leave one out. Predicted: building density named (denser blocks lose more, house-to-house spread), ember count
  named; nothing transfers across all four.
- Setting S1 (house survival): the house layer's loss probability for a house the fire reaches becomes
  P(loss | reached) = s · g(terms), with g the logistic of the terms the compressor names **and** that transfer in at least
  three of four leave-one-out folds (none if none do: then g = 1 and S1 is a single survival share s). Its coefficients
  and s are fitted by maximum likelihood on the four fires with each fire's houses weighted equally; the reported scores are
  the leave-one-fire-out ones (each fire scored with values fitted on the other three). The house layer's existing priors
  stay as they are; only the step from "reached" to "lost" changes. No spread setting changes.
- Rule, fixed now: S1 is kept if, on the leave-one-fire-out scores, the house part of A8 improves on M4 on at least three
  of four fires and beats the constant-rate reference (1.0) on at least two; and no fire's house AUC falls by more than
  0.02. Area scores are unchanged by construction and reported for completeness.
- Predicted: kept; house part Marshall 0.80 to 0.90, Tubbs 0.95 to 1.15, East Troublesome 0.95 to 1.10 (its loss is mostly
  houses the model never reaches), Camp 1.05 to 1.25; beats 1.0 on Marshall and one of Tubbs or East Troublesome.
- If kept, M5 = M4 + S1 with the all-four-fire fit, and the FREEZE draft is regenerated for M5 under A34's terms.

### A36 (30 Nov 2026, 12:30 AM ET): blind-fire registration for M5, before any blind outcome is read

Seen: every calibration result through A35 and the owner's go (Kyle, 30 Nov, decision card: calibrate houses first, then
lock the model and open the blind fires). No blind perimeter, damage point or progression has been read by any code or
person in this work; A3's per-fire destroyed totals (USGS summary table) were seen on 23 Nov and are said beside G4.
- Model: M5 exactly as `physics/fire/FREEZE.json` (FireSim commit, flags, priors, s = 0.712, scoring-code commit). The
  scoring script refuses any blind fire whose run commit differs from the freeze (section 1, Seal). 8 seeds per fire.
- Fires: section 1's six blind fires, with A1 to A3's data rules (fuels: LANDFIRE version preceding each fire; F1 uses
  the USFS ADS years up to the fire year where the fire's region is covered; buildings and damage per A1 to A3; DINS for
  scoring only). Chimney Tops 2 runs only if pre-fire LANDFIRE 1.4.0 fuels are in hand; otherwise it is dropped from G3
  and its house gates read "not scored", as A1 and A3 say. Ignition times from the cited official records (A3).
- Order of work, fixed: (1) inputs for each blind fire are prepared from pre-fire data only (fuels, terrain, HRRR
  weather, buildings without any damage label, ignition point and time); (2) every run finishes and its outputs are
  committed; (3) only then does the scoring code read perimeters and damage records, once per fire, and write the results.
  Perimeter outline times use A19's VIIRS-pass rule where FEDS is the source.
- Scores and gate: section 3's scores and section 5's gate G1 to G5 exactly as written, with A1 to A3's "not scored"
  conditions; the A34 baselines (no spread, constant house rate, circle of the observed final area) and E0 reported
  beside M5 on every fire. Nothing in the gate changes after a blind result is seen.
- Predicted, said now: G3 (median Jaccard >= 0.51) fails (calibration overlaps at the last outline were 0.41 to 0.54);
  G2 (median AUC >= 0.70) passes on the scored fires; G4 and G5 uncertain; overall result **fail** on G3 at least.

### A37 (30 Nov 2026, 1:10 AM ET): blind-fire inputs that do not use the outcome

Seen: A36 and the run session's list of expected gaps (no blind data opened or listed).
- Domain box: a square centred 10 km downwind of the ignition point along the HRRR (or, without HRRR, station) mean
  10 m wind direction over the first 12 hours, side 50 km, plus 5 km on every side; if the modelled fire reaches the box
  edge in any seed, that fire's result says so and the box is not changed. No perimeter is used to draw it.
- Buildings as model input: Overture footprints only (release 2026-11-18.0, as A1), which postdate every fire; damage
  record points (DINS, USGS) are never model inputs, because where they lie reveals the damaged area. The share of
  damage-record buildings with no footprint within 15 m is reported per fire at scoring (A1).
- Weather where HRRR does not reach (Lahaina; any hour missing before HRRR's archive): station observations as section 2
  allows, IDW as for the calibration fires; said beside the result.
- F1: ADS years up to the fire year where the fire's Forest Service region is covered; where it is not (Hawaii), F1 changes
  nothing and that is said.
- Chimney Tops 2 runs only with pre-fire LANDFIRE fuels (A1, A36).

### A38 (30 Nov 2026): blind-fire run rules for the questions the input step raised, before any blind run

Seen: FireSim 634a40a `results/a36/INPUTS.md` and `input_check.json` (inputs for Almeda, Lahaina AM and PM, Smokehouse
Creek, Eaton and Palisades; Chimney Tops 2 not ready, no LANDFIRE 1.4.0). No blind run, perimeter, progression or damage
record has been read. Two things in the inputs used the outcome and are disclosed here: (i) the station lists were
picked by distance from each fire's final-perimeter centroid, and (ii) the Lahaina centroid's coordinates were seen in
that step's log. No perimeter shape, area or damage was read.
- **Stations re-picked without the outcome.** Every blind fire's station list is rebuilt by distance from the official
  ignition point, with the same radius and count rule as the calibration fires; the old lists are kept beside the new
  ones in `input_check.json` and not used. Domain boxes already follow A37 (ignition plus first-12 h wind) and stand.
- **Run length.** Every blind fire runs 72 simulated hours from ignition under the frozen `--max-minutes 115` cap.
  Scoring follows section 2: perimeter overlap at every mapped outline inside the first 24 h, and G3 read at the last
  such outline. Where a fire has no mapped outline inside 24 h, the window extends to its first outline, at most 72 h;
  only outline time stamps are read to apply this, at scoring. Buildings are scored on the whole record, with the share
  inside the window reported, as section 2 says.
- **Lahaina.** The morning ignition and the afternoon re-ignition (both official records, A3) run as two runs. Lahaina is
  one fire at the gate: its burned area is the union of the two runs' burned cells and a building's loss probability is
  1 - (1 - p_AM)(1 - p_PM), seed by seed.
- **Big towns (Eaton, Palisades) and the time cap.** Seeds are split across runs with `--seed-start` (seed 0 alone first,
  as a timing run that counts as seed 0; then the other 7 in groups sized so each run is expected under 100 minutes),
  merged with `scripts/merge_seeds.py`. Every run stays under 2 h. A seed that hits the cap keeps its partial result,
  and the fire's result says how many seeds stopped early and at what simulated hour. No seed is re-run or dropped.
- **F1 cells with no rule** (fuel-and-disturbance pairs the LANDFIRE ruleset does not list, seen in Almeda and Eaton):
  left at their pre-fire fuel, as F1 does on the calibration fires; their count and area are reported per fire.
- **Box edge and offshore centre.** As A37: a box centred offshore (Palisades) or a fire reaching the edge in any seed
  (Smokehouse Creek is expected to) is run as drawn; the result says how many seeds reached the edge and at what hour.
- **Chimney Tops 2** stays dropped until pre-fire LANDFIRE 1.4.0 fuels are in hand (A1, A36); its house gates read "not
  scored" and the gate is read on the fires that ran.
- Predictions are A36's, unchanged.

### A39 (30 Nov 2026, 8:30 PM ET): compressor on which houses burn, with house spacing, after the blind score

Seen: the A36 blind score (FINDINGS-FIRE, FireSim cdeb124): M5's house ranking is near chance on Almeda, Eaton and
Palisades (AUC 0.40, 0.46, 0.50) and a flat rate beats it everywhere; the research review's terms (gridzip-lab main,
`physlib/fire_research.py`, PROTOCOL-20 part F). The five blind fires are now spent (FINDINGS-FIRE) and may be used for
exploration; no claim from this search is a blind result. No new fire run: only saved M5 runs are read. CPU only.
- Data: T3 house tables (population B) for the seven fires with damage records: Marshall, Tubbs, East Troublesome, Camp
  (calibration) and Almeda, Eaton, Palisades (spent blind), from the saved M5 8-seed runs. y = destroyed (1) or not.
  Offset: M5's log-odds per house (clipped at 1e-4), so terms explain what M5 misses; a second pass with no offset (a
  constant per fire) asks what explains loss on its own.
- Terms: the existing house terms (`bld100`, canopy within 30 m, model flame length and ember count at the house,
  distance to wildland edge) plus, from the research file, `ssd` and `ssd_close` (SSD = edge-to-edge distance from each
  Overture footprint to the nearest other footprint; damage points without a footprint within 15 m use the point's
  distance to the nearest footprint) and `house_neighbours_lost` computed from the **model** (share of footprints within
  30 m that the model lit earlier, seed-mean). The same term computed from the record's outcomes is shown as a diagnostic
  only, never as a lead, because it uses the outcome. `year_built` is not available from open data (Overture carries no
  year) and is left out; that is said. Spread terms of the research file wait for their own amendment.
- Checks first: a planted check (y drawn from M5 plus a known ssd coefficient of -0.8 per ln unit on one fire's houses;
  the search must name ssd with the right sign and within 30 % of the size), and a noise twin (a shuffled ssd within
  each fire must not be named).
- Search: `physlib.guards.analyse` MDL, `--thin=5`, pooled and each fire alone; leave-one-fire-out over seven folds.
- Rule, fixed now: a term is a **lead** if it is named pooled, keeps its sign on at least 6 of 7 fires alone, and lowers
  held-out bits per building in at least 5 of 7 folds. A lead goes to a later model amendment; nothing here changes M5.
  Also reported: held-out bits of a spacing-only model (constant per fire + named terms, no fire model) against B0, B1,
  B2 and M5 on each fire.
- Predicted: `ssd` (negative: closer houses lose more) and the model's `house_neighbours_lost` are leads; `ssd_close`
  named but not a lead (it duplicates ssd); the spacing-only model beats M5 on held-out bits on at least 5 of 7 fires and
  beats B0 on at least 4.

### A40 (1 Dec 2026, 12:00 AM ET): re-measure house spacing on outlines mapped before each fire

Seen: A39's result (FINDINGS-FIRE A39): spacing named with a positive sign, opposite to the research; damage records
with no Overture outline within 15 m were lost at 30 to 96 % against 8 to 28 % with one. FireSim sandbox case H6 tests
whether deleting lost houses' outlines flips the sign (answers fixed in `sandbox/CASES.md` before it ran).
- Pre-fire outlines, open and allowing commercial use: Overture Maps buildings, the latest release dated before each
  fire's ignition (Eaton and Palisades: a release before 7 Jan 2025); for the 2017 to 2021 fires, Microsoft US Building
  Footprints (ODbL 1.0, released 2018; imagery dates vary and are reported per fire where the data carries them). Where
  no outline set predates a fire (Tubbs, Camp if the Microsoft imagery postdates them), that fire is reported as "no
  pre-fire outlines" and left out of the spacing terms, not filled.
- SSD and `ssd_close` are re-measured exactly as A39 defines them on these outlines; damage points are joined within
  15 m and the joined share is reported per fire, next to A39's.
- The A39 search is re-run unchanged except for the outline source (same terms, offset, thinning, folds and lead rule),
  with the Bernoulli code if it has passed its own planted check first (else the A39 Gaussian code, said beside it).
- Predicted: the joined share rises to at least 90 % on every fire with pre-fire outlines, and `ssd` turns negative
  (closer houses lose more) and stays a lead; if it stays positive, the A39 sign is not the footprint artifact and that
  is reported as such.

### A41 (1 Dec 2026, 1:00 AM ET): a research-shaped house-to-house step (N1), sandbox first, then the seven fires

Seen: FireSim sandbox H1 to H6 (`sandbox/REPORT.md`, 0c1e9e5): M5's neighbour step is too weak within 6 m (0.55 to
0.70) and too far-reaching (0.28 at 15 m, 0.07 at 30 m), has no wind term, and in a town fire M5's own neighbour
signal anti-correlates with its losses (-0.26), so its town losses do not come from the cascade. A40 (FINDINGS-FIRE):
on pre-fire outlines closer houses lose more (-0.45), not a lead on five fires; model embers are a negative lead.
- Setting N1 (`--neighbour-kernel nist`), taken from research with no fitted number: when house i lights, an unlit
  house j at edge distance d lights `tau_s` later with chance p0 exp(-(d / d_r)^4), p0 = 0.95, d_r = 9.6 m (NIST IR 8436:
  a burning wall's radiant reach at 4 m/s, embers excluded). Downwind of i (bearing within 90 degrees of the 20-ft
  wind at i), d_r = 9.6 (1 + max(U - 4, 0) / 4) m, with U the 20-ft wind in m/s; elsewhere 9.6 m. Cutoff 3 d_r.
  Brands, flame and ember lighting and S1 stay as M5. The exponent 4 and the downwind growth are stated choices, not
  sourced constants; they are said beside every result.
- Sandbox first (FireSim `sandbox/CASES.md` H7, H8, fixed before the code runs). Only if H7 passes does N1 go to the
  fires.
- Fires: the seven fires with damage records (four calibration, three spent blind) rerun with M5 + N1, 8 seeds, the
  frozen command otherwise, CPU only, 115-minute cap. These fires are all spent: the result is exploration, never a
  blind claim.
- Rule, fixed now: N1 is kept as a candidate if, against M5 on the same fires, the house part of A8 improves on at least
  5 of 7 fires, median house AUC rises by at least 0.05, and median Jaccard at each fire's scored outline falls by no
  more than 0.02. If kept, a new candidate M6 is frozen only after a fresh blind set is registered (A2's USGS release,
  split rule written before any outcome is read).
- Predicted: H7 passes; H8's own-neighbour correlation turns positive (>= 0.3); on the fires N1 is kept, with the
  biggest gains on Eaton and Palisades (dense towns) and little change on East Troublesome.

### A42 (1 Dec 2026, 1:15 AM ET): a fresh blind set for the next frozen candidate, chosen by rule before any outcome is read

Seen: the A36 blind score (the six section-1 blind fires are spent or, for Chimney Tops 2, unrun); A2's USGS release
(doi.org/10.5066/P1QX6UXD, CC0) and its per-fire summary table of exposed and destroyed counts (seen 23 Nov, A3). No
building point, perimeter or raster of any fire named below by the rule has been opened.
- Pool: every fire in the USGS release with at least 50 buildings destroyed, ignition 2016 or later (so pre-fire
  LANDFIRE 2014 or 2016 fuels exist; a fire after 2020 takes LANDFIRE 2020, after 2022 is outside the release), outside
  the ten fires of section 1, and with HRRR weather for its first 72 h (2016-08-23 on). Fires in the pool are listed by
  code from the summary table's identifiers and dates only, and the list is committed before any of their data is
  downloaded.
- Draw: from the pool, 10 fires by a seeded draw (seed 20261201, numpy default_rng, `choice` without replacement over the
  pool sorted by the release's fire identifier), stratified so that at least 3 fall outside California if the pool has
  them. The draw's code and output are committed with the list. These are the blind set for the next frozen candidate
  (M6 or later); nothing is tuned on them, and they open only after that candidate's FREEZE.json exists, as A36 did.
- Damage record: the USGS release itself (burned / unburned), population A and B as A3; DINS where it exists is
  scored beside it. With ten fires, three or more outside California, A1's "not scored" condition lifts.
- Gate: section 5 unchanged (G1 to G5), with A38's run rules (72 h, stations from the ignition point, box per A37) and
  pre-fire building outlines per A40 where they exist (the share without is said).
- This amendment chooses fires only. It changes no model and no gate.

### A43 (2 Dec 2026, 3:30 PM ET): after N1 fails, the fire does not reach the houses that burned; burnable urban fuel (U1), research, compressor and sandbox first

Seen: A41 on five of seven fires (FireSim `results/a41/TABLE.md`, b2ba7e9): N1 improves the house part on 1 of 5
(Marshall), so A41's keep rule cannot be met whatever Eaton and Palisades show; N1 is not kept. Per-seed burned area
(`results/a41/*/result_s*.json`): Almeda is bimodal, 6 of 8 seeds burn 0.00 km2 (the fire dies at ignition) and 2 burn
594 and 835 km2 against 23 km2 mapped at 17 h. East Troublesome's modelled front stops 10 to 15 km short of the
lost-house clusters on the east side (map.png), model expected losses 66 against 618 recorded. Camp expects 9,556
against 16,493. Where the front reaches the houses (Marshall, Tubbs, Camp) house AUC is 0.76 to 0.89; where it does
not (East Troublesome, Almeda) it is 0.43 to 0.53.

Research opened (2 Dec):
- Zamanialaei et al. 2025, Nat. Commun. 16:8041 (PMC12394485): XGBoost on DINS 2017-22 with construction, spacing,
  flame and ember exposure; per-fire AUC 0.635 (Kincade) to 0.841 (Glass), 0.833 pooled; split by stratified 80/20,
  no fire held out. Structure separation distance ranks first overall, flame length first on Tubbs.
- Troy et al. 2022, IJWF 31:586 (Camp): construction, year built and defensive action dominate; spacing not analysed.
- Moran et al. 2025, IJWF 34 WF24132: Rothermel systems treat urban cells as nonburnable (FBFM 91); a burnable urban
  fuel model (BU1, or the stock FM9 hardwood litter as its nearest match, RMSE 0.14 km/h against BU0) targets the
  0.81 km/h mean urban spread of seven fires; on Marshall in FlamMap, low and medium urban as BU1 moved the
  agreement coefficient from 0.48 (all urban nonburnable) to 0.60.
- Almeda (Next City, quoting Ashland Fire and Rescue): the fire "hopscotched between wildland vegetation, the
  Greenway, adjacent fields, and neighborhoods", embers up to a mile ahead.
- East Troublesome (Wikipedia, citing NCAR 2022): over 40,000 ha in one day, beetle mortality 70 to 90 %, models
  "vastly" underpredicted; NCAR's updated dead-fuel map improved WRF-Fire's burned-area forecast by 38 % (the NCAR study
  itself not yet opened, so the number is not used).
Reading: the published house-level ceiling with construction data is AUC about 0.64 to 0.84 per fire; FireSim already
reaches 0.76 to 0.89 where its front reaches the town. The house rules are not the binding limit. The fire's reach is:
it never gets to the burned towns (East Troublesome), or it dies or runs away in an urban-field mosaic (Almeda).

Steps, in this order; each is written up before the next starts:
1. Diagnose Almeda's knife-edge (no model change): fuel codes within 500 m of the ignition point, the seeds' first
   hour (cells lit, embers, spot fires), and the share of FBFM 91 along the mapped Bear Creek corridor. Recorded in
   FINDINGS-FIRE.
2. Compressor: add terms to `physlib/terms.py` (one Term each, formula, plain meaning, source): developed-cell share
   between ignition and building (FBFM 91 path share), distance to the nearest burnable non-urban cell, and the
   Moran BU1 / FM9 spread rate at the run's wind and moisture. Planted check and noise twin as A21; search
   leave-one-fire-out on the seven fires against M5's house errors with the untimed neighbour metric and the Bernoulli
   code. A term that pays is a lead, not a fitted correction.
3. Setting U1 (`--urban-fuel fm9`): FBFM 91 cells whose LANDFIRE EVT (already on disk for F1) is named "Developed-Low
   Intensity" or "Developed-Medium Intensity" burn as FM9; "Developed-Open Space" as FM9 too, since LANDFIRE gives those
   cells FBFM 91; "Developed-High Intensity", "Developed-Roads", water and building cells stay nonburnable. The EVT
   names, not codes, are the rule, because codes differ between LANDFIRE versions. No fitted number: FM9 is a stock
   model and the class rule is stated here.
4. Sandbox (FireSim `sandbox/CASES.md` U1 to U3, answers fixed before the code runs): U1 a flat grid of developed-low
   cells at 15 m/s wind and very low moisture, head rate within 0.81 km/h +- 50 %; U2 an ignition in a field next to a
   greenway corridor surviving in >= 7 of 8 seeds; U3 a grass-to-town edge where the front enters the town (M5 stalls).
   Only if U1 to U3 pass does U1 go to the fires.
5. Fires: the seven fires with M5 + U1, 8 seeds, the frozen command otherwise, CPU only, 115-minute cap, no new seeds
   inside another job's memory window. Exploration only (all spent). Rule, fixed now: U1 is kept as a candidate if the
   median Jaccard at each fire's scored outline rises by at least 0.03, Almeda burns more than 0 km2 in at least 6 of
   8 seeds with median area ratio between 0.33 and 3 at its scored outline, and the house part improves on at least 4
   of 7 fires. If kept, M6 is frozen and scored on A42's blind set.
- Predicted: U1 fixes Almeda's dead seeds, raises Marshall and Eaton Jaccard, does little for East Troublesome (that miss
  is timber spread, A25 to A32), and the keep rule is met.

### A44 (2 Dec 2026, 7:40 PM ET): U1 fails its sandbox; U1b keeps embers off town cells, sandbox first

Seen: A43 step 1 (FireSim `results/a43/almeda_diagnosis.md`, c42dbfe): Almeda's ignition point sits in town (FBFM 91 is
94 % of cells within 100 m); its 15 m circle lights one 91 cell and a two-cell TL3 patch; seeds 1 and 4 throw embers
in hour 1 and run away, the other six never throw one in 72 h, identically under M5 and N1. A43 step 4 (FireSim
`sandbox/CASES.md`, results_town_u1.json, c294598 + this commit): U1 passes U1, U3, U4 and **fails U2** (survives 8 of 8
seeds but 0.66 to 0.69 km2 against a 1 km2 bar); in U3 the town front runs at about 2.7 km/h, three times the 0.81 km/h
research pace, because embers start spot fires on every burnable town cell. Under A43, U1 does not go to the fires.
- Setting U1b (`--urban-fuel fm9n`): U1's fuel, but embers cannot light FM9 town cells (FlamMap's convention, Moran et
  al. 2025). Houses and wildland cells still take embers; a burning house still lights its cell. No fitted number.
- Sandbox U5 and U6 (FireSim `sandbox/CASES.md`, fixed before U1b runs). Only if both pass does U1b go to the fires.
- Fires: as A43 step 5 with U1b in place of U1; A43's keep rule unchanged. Before that, A43 step 2 (compressor) runs on
  the saved M5 runs as written.
- Predicted: U5 and U6 pass; on the fires U1b fixes Almeda's dead seeds only where the fire can reach FM9 cells from its
  first cells (it can: the ignition circle touches a 91 cell that U1b makes FM9 if its EVT is Developed-Low/-Medium/-Open).

### A45 (4 Dec 2026, 1:30 PM ET): fire size wrong both ways on seven fires; research, then compressor on where the spread goes wrong

Seen: A41 scored on all seven fires (FireSim `results/a41/TABLE.md`, 149fb8f; FINDINGS-FIRE A41, f4f73de). M5's area ratio at
each scored outline: Eaton 3.17 and Almeda 3.10 (too large), Palisades 0.33 and East Troublesome 0.51 (too small),
Marshall 0.71, Tubbs 1.41, Camp 1.35. Expected houses lost against recorded: Eaton 39,168 vs 9,419; East Troublesome 73
vs 618. A44 (U1b) is held by the owner; nothing here runs a fire.

Research opened 4 Dec (quotes and URLs in FireSim `docs/research/A45_size_bias.md`):
- Eaton: about 10,600 ac by 10:36 am on 8 Jan (Cal Fire via Wikipedia); LA County after-action report: aircraft grounded
  at 6:45 pm, winds "90 mph in the Eaton Fire area and 65 mph in Altadena", spot fires in west Altadena before the main
  front. Suppression was near nil overnight, so it does not explain a 3x overshoot.
- Palisades: 11,802 ac at 11:45 am on 8 Jan. ERF-LSFIRE (PNNL preprint, level-set Rothermel, LANDFIRE, HRRR, no spotting)
  gets final area within -6 % when started from an observed perimeter.
- Hernandez et al. (IJWF WF22128, 1,853 California fires, WFA-e): timber "strong underprediction" (MAPE ~67 %); "High
  winds generally led to overestimation, while low winds led to underestimation". Cruz and Alexander: under-prediction in
  75 % of 49 datasets.
- Cao and Fovell 2018 (Santa Ana WRF): sites with high roughness are over-predicted by the model wind; roughness is "a
  principal control". Fovell and Capps 2025: HRRR-era wind bias +1.42 m/s at SCE stations, 97 % positive.
- Already in FireSim: canopy-sheltered midflame wind (GTR-266 eq. 12, `crown.waf`), beetle-kill fuel rules (A32 F1),
  burnable town fuel (A43/A44, held).
Reading: the two overshoots are high-wind fires running into towns (model wind too strong over rough, built ground, and
towns already reached by embers); the two undershoots are timber or steep chaparral first-day runs (under-prediction
bias of Rothermel-type spread). One wind or rate change cannot fix both directions; the compressor must say which
cells are wrong before any setting.

Steps:
1. Compressor (no model change): on the saved A41 M5 runs, per 30 m cell inside the union of the model and mapped
   outlines at each fire's scored time, label over-burned (model only), missed (mapped only) and agreed. Terms, each in
   `physlib/terms.py` with formula, meaning and source: HRRR 20-ft wind speed at the cell's arrival hour; surface
   roughness z0 from LANDFIRE EVT class (developed, forest, shrub, grass; values from a cited table); canopy cover; fuel
   group (grass, shrub, timber litter/understory, slash, urban); slope; whether the cell was first lit by a spot fire;
   relative humidity and hour of day at arrival; distance from the ignition. Planted check and noise twin as A21;
   leave-one-fire-out, Bernoulli code; a term is a lead if it lowers held-out bits on at least 5 of 7 fires and keeps its
   sign on at least 5 of 7.
2. Only after step 1 is written up: a candidate setting built from published constants for the leading term(s), with
   sandbox cases fixed before it runs, then (owner's word needed) the seven fires. Scoring against a timestamped 24 h
   observed area (Cal Fire / NIFC) beside the scored outline is added to the report from now on, as a disclosure, not a
   gate.
- Predicted: wind speed over high-roughness (developed) cells and spot-fire origin lead for over-burned cells; timber
  fuel group leads for missed cells.

### A46 (4 Dec 2026, 11:55 PM ET): town fire as house-to-house spread; research terms, house-level compressor, then sandbox

Seen: the research note "How fire spreads through towns" (5 Dec 2026; raw notes in project files
`wildfire/urban_research/r1_structure_spread.md`, `r2_building_data.md`, `r3_urban_wind.md`; FireSim
`docs/research/urban_fire_research.md`, 8540592, from the device). Findings it rests on, each from a source opened there:
spacing and burning-neighbour count lead loss in the Camp Fire (Knapp et al. 2021: survival 0.058 within 18 m of a
destroyed structure vs 0.354 beyond); IBHS 2025: conflagration at 2.4 to 4.3 m gaps, isolated ignitions at 9 to 21 m;
without embers from burning houses modelled town spread stops beyond about 30 m (Purnomo et al. 2024); SWUIFT's house
ember output 306.77 e^(0.1879 v) A_roof with landing distance lognormal(ln 30v, 0.3) (Masoudvaziri et al. 2021); the
timber heat dose sum (q - 10)^1.6 dt >= 6390 (Cicione et al. 2021); Hamada's reach 1.15(5 + 0.5 v) m (via Research
Square rs-3801162; original not opened); material odds from CAL FIRE DINS (Troy et al. 2022; Syphard and Keeley 2019).
Already searched and not repeated as new: SSD and ssd_close (A39, A40: closer houses lose more, -0.45, not a lead on
five fires), house_neighbours_any (A40/A43), model ember count (A40: negative lead). A44 (U1b) is still running on the
seven fires; nothing here runs a fire. CPU only.

Units and offsets:
- Buildings of population B (A39/A40 house tables, pre-fire outlines of A40, record joins as there), seven fires.
  y = destroyed (1) or not. Pass 1: offset = M5's log-odds per house (A39, clipped at 1e-4). Pass 2, after A44's runs
  are complete: offset = M5+U1b's log-odds from the A44 runs, the same search unchanged. A term is read against each
  pass separately; pass 2 is exploration on spent fires like pass 1.
- Every neighbour reading uses the **model's** lit houses (seed mean), never the record's outcome. A reading built from
  the record's outcome may be shown as a diagnostic beside, never as a lead (A39's rule).

Inputs (open, commercial use allowed): pre-fire outlines as A40; building height from FEMA USA Structures (US public
domain), else Microsoft footprint heights (CDLA-Permissive-2.0), else 6.0 m with a flag column `h_filled`; the model's
own 20-ft wind (HRRR) and arrival grids from the saved runs; LANDFIRE canopy cover. Fill shares are reported per fire.

Library URBAN_A46 (all seven fires), each a `Term` in `physlib/terms.py` with formula, meaning and source:
1. `gap_regime_close`: 1[edge gap to nearest building < 4.3 m]; `gap_regime_far`: 1[gap > 9 m] (IBHS 2025).
2. `density_100`: ln(1 + buildings per ha within 100 m of the footprint centroid) (Syphard et al. 2014; Kenny 2026
   news release only, said).
3. `nbr_lit_18`, `nbr_lit_100`: ln(1 + seed-mean count of buildings within 18 m / 100 m the model lit) (Knapp 2021).
4. `rad_dose`: ln(1 + sum over buildings j within 100 m of p_j 0.35 HRR / (4 pi R_ij^2) / 1 kW m^-2), p_j = share of
   seeds lighting j, HRR = 10 MW fixed for every house (Purnomo 2024 form; 10 MW a stated round value from the 10 to 14 MW
   peaks quoted in the device note), R = centroid distance clipped at 3 m.
5. `rad_dose_wood`: 1[the house's 30 m cell's rad_dose flux held over 60 min reaches the wood dose 6390, i.e.
   (q - 10)^1.6 x 3600 >= 6390 with q in kW m^-2] (Cicione 2021; 60 min the FENZ Report 80 fully involved time, rounded).
6. `hamada_bridge`: 1[gap to the nearest model-lit building < 1.15(5 + 0.5 v)], v = model 20-ft wind (m/s) at that
   building's mean arrival hour.
7. `downwind_lit`: sum over lit j within 100 m of p_j cos(theta_ij) / R_ij^2, normalised by sum of p_j / R_ij^2 (zero if
   none), theta_ij = angle between the wind at j's arrival and the bearing j -> house (SWUIFT 2021 downwind gate).
8. `house_embers`: ln(1 + sum over lit j of p_j 306.77 e^(0.1879 v_j) A_roof,j f(x_ij) g(y_ij)), f = lognormal pdf of
   downwind distance with mu = ln(30 v_j), sigma = 0.3, g = normal pdf of crosswind offset, sd 4.85 m, units per m^2
   (SWUIFT 2021); A_roof = footprint area.
9. `ember_pile_crit`: ln psi_crit(v_mid), psi_crit = 0.211 / ((v + 0.073)(4.111 - v)) g cm^-2, v = midflame wind at the
   house (model's WAF), clipped to [0.1, 4.0] m/s (De Beer et al. 2023 via ELMFIRE tech reference).
10. `shelter`: ln S, S = U(2 m) / U(10 m open) from lambda_p, lambda_f over a 100 m window: Macdonald 1998 zd and z0
   (alpha 4.43, beta 1.0, C_D 1.2; via Grimmond and Oke 1999, original not opened), the log law from 60 m (WindSim
   `layer1/gust.py` blending height), then Belcher, Jerram and Hunt 2003 exponential decay to 2 m. Castro 2017's caveat
   (regular arrays) is said beside any result.
11. `lee_cavity`: 1[house inside the lee cavity of an upwind building at the window-mean wind direction], cavity length
   L_r = 1.8 W / ((L/H)^0.3 (1 + 0.24 L/H)) (QUIC-URB form via Bernard et al. 2023).
12. `canopy_ring`: mean LANDFIRE canopy cover 30 to 100 m from the centroid (Knapp 2021: canopy at 30 to 100 m mattered,
   0 to 30 m did not).
Not built: a street-width channelling term (Li et al. 2015: no Venturi gain in converging passages).

California pass (Camp, Eaton, Palisades, Tubbs; DINS fields as recorded, with "Unknown" its own indicator, never
filled): `roof_wood`, `vent_unscreened`, `window_single`, `deck_wood` (on-grade or elevated), `fence_combustible`,
`eaves_unenclosed`, `built_2008_on` (Chapter 7A; Tubbs has no year built, so this term runs on three fires). Known bias,
said beside every result: attributes of destroyed houses are often coded Unknown or read from debris, so missingness
depends on the outcome.

Checks first (as A39b): planted check, y drawn from the offset plus 0.8 per sd of `house_embers` on the fire with the
largest sum p(1 - p); pass if the pooled search names it with a positive sign within 30 % of 0.8 per sd. Noise twin:
every reading shuffled within each fire; pass if the pooled winner is empty. Thinning: the smallest of 1, 2, 5 at which
the noise twin passes (A21's way); said beside the result.

Search: Bernoulli code (`physlib/bernoulli.py`), logit P = offset + c_fire + b . terms, pooled and each fire alone; 19
within-fire permutations as null; 30 block-bootstrap re-searches (3 km blocks); leave-one-fire-out held-out bits.

Rule, fixed now:
- All-fire library: a term is a **lead** if both checks pass, it lowers held-out bits on at least 5 of 7 fires, and keeps
  its pooled sign fitted on each fire alone on at least 5 of 7.
- California pass: a lead if both checks pass on that pass, it lowers held-out bits on at least 3 of 4 fires (2 of 3 for
  `built_2008_on`) and keeps its sign on at least 3 of 4 (2 of 3).
- A lead changes nothing in M5 or U1b. It goes to a house-to-house setting built from the published constants above, with
  sandbox cases fixed in FireSim `sandbox/CASES.md` before its code runs. Fixed now for that sandbox: two houses at 1.0
  and 1.75 m light 1.2 and 5.45 min after the source is fully involved, within 25 %, and no spread at 3.0 m or more
  (Cicione 2021); a row of houses spreads at 3 to 30 m/min across 2 to 20 m/s wind (nine documented community fires,
  SWUIFT compilation); a spacing sweep gives conflagration (over half the block lit) at 3 m gaps and isolated ignition
  (under a tenth) at 15 m (IBHS 2025). Fire runs of that setting need the owner's word.

Predicted: `house_embers` and `nbr_lit_100` are leads (b > 0: lost more than M5 says where many modelled houses burn
upwind); `rad_dose` is named but not a lead (A41: radiation alone did not help); `shelter` is weak (sign unstable);
`gap_regime_close` keeps a positive sign but lowers held-out bits on fewer than 5 fires (spacing already partly in M5's
neighbour step); on the California pass `roof_wood` and `vent_unscreened` are leads with b > 0.
- A46 amendment (5 Dec 2026, 8:10 AM ET; no A46 table or search result seen): building height order becomes (1) USGS 3DEP
  lidar from a flight before the fire's ignition (US public domain): height = 95th percentile of first-return elevation
  inside the pre-fire outline minus the median ground-classified elevation within 5 m outside it; (2) FEMA USA Structures
  height whose image date is before ignition (owner's go, 5 Dec 8:02 AM ET, "yeah go for it"); (3) 6.0 m. The source of
  each height is a column (`h_src` 0/1/2/3) and its fill share per fire is reported. Post-fire heights are never used.

### A47 (5 Dec 2026, 4:30 PM ET): live-fuel state from greenness (LF1) and an uncertain ignition disc (IG1), sandbox first

Seen: the independent model audit (project files `model-audit/research/fire.md`, items 1 and 2; gridzip-lab Protocol 25
on main): every FireSim config treats herbaceous fuel as fully cured (one domain-wide `live_moisture`); a flat green map
cut sandbox over-burn but slowed the head 14.5 %; Almeda's ignition sits in town (A43 step 1), and A44's U1b made
Almeda burn on every seed at 15.9x the mapped area (FireSim `results/a44/TABLE.md`, bbaae62). The owner (5 Dec, 4:10 PM
ET) asked for NDVI and NDMI as vegetation and moisture indicators and for the sandbox items to keep moving. Research on
satellite live fuel moisture (Landsat, Sentinel-2, data-driven LFMC maps, licences) is running and will be written up
before any satellite map is built; nothing here reads a real fire's satellite data. CPU only.

- Setting LF1 (code): `landscape.fields(..., green=mask, green_moist=(herb, woody))`. Cells where `mask` is true use
  the given live herb and woody moisture in place of the domain value; Scott and Burgan's dynamic curing
  (`rothermel.cured_fraction`, GTR-153) then moves less herb load to dead. Default (no mask, or an all-false mask) is
  bit-identical to M5. First sandbox value: green = herb 1.20, woody 1.20 (fully uncured, the top of GTR-153's curing
  line). The map that feeds the mask on real fires (EVT irrigated classes, or a pre-fire NDVI/NDMI composite) is a later
  amendment, written after the research note.
- Setting IG1 (code): each seed's ignition drawn uniformly over burnable cells within r_ig of the incident point; r_ig =
  0 reproduces M5. Survival (share of seeds alive at 3 h; alive = burned area above 5 ha) is reported as an output.
- Sandbox LF-S1 "corridor in green fields" (as the audit wrote it): 8 km x 4 km, flat, 10 m cells; a 400 m strip along
  x of GR2 with 30 % of its cells SH5 (fixed random pattern, seed 0), herb 30 %; both sides GR2 tagged green; 20-ft wind
  12 m/s blowing 20 degrees off the strip axis; dead 3/4/5 %, woody 60 % outside the green tag; embers on, M5 priors,
  8 seeds, 6 h; point ignition in the strip 1 km from its upwind end. Pass, fixed now: (1) with LF1 on, burned area
  outside the strip <= 0.25 x the strip's burned area in >= 7 of 8 seeds; (2) head arrival 5 km down the strip within
  10 % of LF1-off (median over seeds); (3) every cell tagged not-green gives a bit-identical arrival grid to M5. Report
  beside it: LF1-off outside/strip ratio (predicted above 1).
- Sandbox IG-S1 "island ignition": 2 km x 2 km town (non-burnable) with a 2-cell TL3 patch at its centre, GR2 fields
  from 200 m beyond the patch to the east and to the south-west (each a 1 km band to the scene edge); wind 10 m/s
  toward the east; D1 dead 3/4/5 %, herb 30 %, woody 60 %; embers on (M5 priors); 32 seeds; 3 h. Pass, fixed now:
  (1) at r_ig = 0, surviving seeds are 10 to 60 %; (2) at r_ig = 250 m, survival >= 90 %; (3) with the ignition in
  continuous GR2 (town replaced by GR2), r_ig = 0 and 250 m give the same median area within 5 %.
- If both pass, LF1 and IG1 go together to the seven spent fires only under a later amendment that fixes the green
  map and a keep rule before the runs; the owner's word is needed for those runs.
- Predicted (wording fixed 4:35 PM ET, before any run): LF-S1 passes all three, with the head slower by under 10 % (the strip is not green); IG-S1 passes
  all three.
- A47 plan line (5 Dec 2026, 5:00 PM ET; owner asked to add it to the plan): after the simple greenness map (LF1 fed by
  relative greenness and CWFIS curing on pre-fire HLS composites), build LF2, our own live-fuel-moisture model trained
  from scratch on open data only, as set out in FireSim `docs/research/A47_live_fuel_moisture.md` ("Better version"):
  labels from the National Fuel Moisture Database (via Globe-LFMC 2.0 after its licence is confirmed), split shrub and
  herbaceous; features from pre-sample imagery and weather only (HLS NDVI, NDMI, VARI, NIRv and their per-pixel
  anomalies; NFDRS GSI from HRRR or gridMET; Sentinel-1 VV, VH; LANDFIRE EVT and canopy cover, so vegetation type enters
  as a feature and the type-versus-single-threshold question is tested here); gradient-boosted or monotone GAM, no
  pretrained weights. Gate, fixed now: hold out by site and by region (train California, test Oregon and Great Basin);
  shrub RMSE below 25 % LFMC and beating the NFDRS GSI LFM, the site monthly mean and the simple version on held-out
  sites; grass curing class (< 20, 20 to 80, > 80 %) right on held-out grass sites. Only a passed LF2 feeds fire runs,
  under its own amendment with a keep rule written first.

### A48 (6 Dec 2026, 8:40 AM ET): pre-fire greenness readings against M5's errors, per cell and per house (exploration)

Seen: A47's pre-fire greenness rasters for the seven fires (FireSim `scripts/a47_green.py`, `results/a47_green/`,
980d2be; Landsat 8/9 OLI Collection 2 Level-2, 16 days before ignition against the same window in the five years
before). Seen only as maps: the ndmi_anom map is browner than normal around East Troublesome's start and Almeda, and
greener than normal in the San Gabriel chaparral above Eaton. No reading below has been computed against any outcome
when this is written. A46 pass 1b/2 (FINDINGS-FIRE, adfa92c) is the house baseline. Nothing here runs a fire or
changes M5.

Readings (FireSim `scripts/a48_green_tables.py`, from runs/a47_green/<fire>.npz on each fire's own 30 m LANDFIRE grid):
- Cells: the A45 over/miss tables (same rows: the A45 draw is redone with default_rng(45) and must give back the
  saved y and fuel group on every row, else the fire stops). Per cell: its own ndmi_anom, ndvi_anom, curing, rg.
- Houses: the A46 height tables (runs/a46h_tables, all seven fires). A house cell is town (FBFM 91) and carries no
  greenness, so a house reads the mean over valid cells 30 to 100 m from it (the canopy_ring annulus): ring_ndmi_anom,
  ring_ndvi_anom, ring_curing, ring_rg.
- A cell or ring with no valid value (town, water, gap) takes 0 for the anomalies and the fire's median for curing and
  rg, and a 0/1 column `g_none` marks it (a label, not a switch); g_none enters as its own term.

Terms (GREEN_A48 in `physlib/terms.py`, each b · reading, centred):
- `ndmi_anom`: NDMI this year minus its 5-year median for the window (canopy water against the place's normal; NDMI per
  USGS; anomaly form as Costa-Saura 2021's mean-NDMI term).
- `ndvi_anom`: the same for NDVI.
- `curing`: CWFIS 1 − (NDVI − 0.2)/(NDVI_peak − 0.2), clipped 0..1, NDVI_peak the 5-year all-month 95th percentile.
- `rg`: relative greenness (NDVI − min)/(max − min) over the five prior windows (USGS WFPI).
- Danger line, one global threshold against per-type thresholds, published values only:
  - `dline_global` = 1[curing ≥ 0.20] on every vegetated cell (CSIRO grassland curing function: no spread below 20 %
    curing, Cruz et al. 2015 via CSIRO; used as one line for all vegetation);
  - `dline_type` = 1[curing ≥ 0.20] on grass and grass-shrub cells (FBFM40 GR, GS) only. The chamise line (live fuel
    moisture ≤ 79 %, Dennison and Moritz 2009) cannot be applied yet: no reading here is live fuel moisture in percent,
    and no published NDMI-to-LFMC fit transfers to California (A47 research note: Peterson 2008's site fits do not
    transfer; Costa-Saura 2021 is Valencia). Shrub and timber cells take 0 in dline_type, with that stated beside every
    result. The per-type comparison becomes complete with LF2.
  - For houses, both are the share of valid ring cells above the line (ring_dline_global, ring_dline_type).
- `g_none` as above.

Method and rules, as A45 (cells) and A46 (houses), fixed now:
- Cells: `physics/fire_a48.py --cells`, A45's search with GREEN_A48 in place of SPREAD_A45, no offset; over and miss
  sides separately. Planted check on `curing` (over side) and `ndmi_anom` (miss side), 0.8 per sd on the fire with the
  largest sum p(1−p); noise twin; null = readings shuffled within fire (A46 fix). Lead: both checks pass, lowers
  held-out bits on ≥ 5 of 7 fires and keeps its sign on ≥ 5 of 7.
- Houses: `physics/fire_a48.py --houses`, A46's search on M5's offset and on U1b's; planted `ring_ndmi_anom` on the
  fire with the largest sum p(1−p); same null and lead rule (5 of 7, 5 of 7).
- Global versus per-type: dline_type is judged better than dline_global only if it is a lead and dline_global is not,
  or both are leads and dline_type lowers held-out bits on more fires. Otherwise one global line is kept.
- A lead changes nothing in M5; it feeds LF1's green map only under a later amendment with a keep rule written first.

Predicted (fixed before any reading is computed):
- Over side: `ndmi_anom` is a lead with b > 0 (cells wetter than normal are over-burned: M5 treats every herb as fully
  cured); `curing` with b < 0, named but not a lead.
- Miss side: no greenness term is a lead (missed cells are timber and steep first-day runs, A45).
- Houses: no greenness term is a lead on either offset (town loss runs house to house, A46).
- Danger line: dline_type is not better than dline_global (one global line kept).

### A49 (6 Dec 2026, 7:55 AM ET): houses light the vegetation next to them (TG1), sandbox "garden town" first

Numbered A49 because A48 (greenness compressor terms) is being written on the owner's machine. Seen: A46 with real
heights (FINDINGS-FIRE adfa92c): canopy_ring (vegetation 30-100 m from a house) is the one lead on M5 (7/7 held-out,
5/7 sign); the audit's item 4 (project files `model-audit/research/fire.md`, TG1 and sandbox TG-S1): FBFM 91 is
non-burnable, so in M5 a burning house can light other houses but never the gardens and trees beside it, and the
front cannot re-enter vegetation through a town. Nothing here reads a real fire. CPU only, cloud.

- Setting TG1 (code, FireSim `firesim/structures.py`): when a house lights at time t, each burnable, unburned cell whose
  centre is within `veg_r` of the house's footprint edge becomes a level-set ignition at t + `tau_v` with chance
  `p_v` x s_flame of that house. Values, stated choices and not sourced: veg_r = 15 m (the audit's 15 m), tau_v = 10
  min (same as the ember delay), p_v = 0.5. veg_r = 0 (the default) draws no random numbers and is bit-identical to
  M5. Embers landing on burnable garden cells already light them through the M5 ember step; that is the canopy_ring
  path and is not changed.
- Sandbox TG-S1 "garden town" (from the audit, adapted to one block per run so blocks cannot light each other): each
  run is 1.5 km across the wind x 3 km along it, 10 m cells, flat. Upwind 1 km of GR2 (columns 0-99), then 2 km of
  town: FBFM 91 cells, 150 m^2 houses (disc) on a square grid with 4, 10, 20 or 40 m edge-to-edge spacing (one block
  per run), first house column 15 m inside the town edge. Garden share g of town cells (not under a house) are GR1 or
  TL1 (half each, fixed random pattern, seed 0); g = 0.30 unless stated. Wind 15 m/s toward +x (20-ft), D1L1 moisture,
  M5 ember and house priors (`embers.PRIORS`, `structures.PRIORS`), line ignition along column 1, 8 seeds, 4 h.
- Town front pace (defined now): over houses in the middle 1 km of rows, t_a = median lighting time of the houses
  within 100 m of the town edge, t_b = median lighting time of the houses 900-1000 m into town; pace = 900 m / (t_b -
  t_a). If fewer than half the t_b houses light within 4 h, pace is below 900 / (240 - t_a) and is counted at that
  bound. Median over seeds.
- Pass, fixed now:
  1. TG1 on: median town pace in the 4 m and the 10 m blocks is each within 3-30 m/min (the SWUIFT compilation of nine
     WUI fires, via the audit's R1 note).
  2. TG1 on, embers off (ember generation 0 and house brands 0): the 40 m block loses <= 5 % of houses beyond the first
     house column (Purnomo's 40 m limit), in the median seed.
  3. TG1 on: with every house fire-resistant (s_flame = s_ember = 0.1), the 10 m block loses >= 50 % fewer houses than
     with ordinary houses (median over seeds).
  4. With g = 0, TG1 on gives bit-identical house lighting times and arrival grids to TG1 off; and TG1 off with the
     default arguments reproduces the A44 sandbox U5 house counts in `sandbox/results_town_u1b.json` exactly.
- Report beside it, not gating: the same four blocks with TG1 off (M5) at g = 0.30, and the share of houses lit by
  each cause.
- Predicted (written before any run): rule 4 passes; rule 3 passes; rules 1 and 2 uncertain (the M5 house priors are
  uncalibrated, and garden embers may carry the 40 m block without house-to-house steps).
- If TG-S1 passes, TG1 goes to the seven spent fires only under a later amendment with a keep rule written first and
  the owner's word for the runs (THE-COW, CPU).

### A51 (6 Dec 2026, 9:05 AM ET): embers cannot light green cells (LF1b), sandbox LF-S1 again

Numbered A51 because A50 (the screen of new readings, owner's machine) is written there. Seen: LF-S1 under A47 failed
rule 1 (outside/strip 0.52-0.63 with LF1 on vs 6.3-6.7 off); what still burned outside the strip was ember spot fires
in the green fields (FINDINGS-FIRE 574715a); A48's partial result (owner's machine) that a single curing line (curing
>= 20 %) is the one lead on over-burned cells. The owner (6 Dec, 8:45 AM ET) asked to add the missing variables
together, not one at a time. CPU only, cloud. The LF-S1 scene is synthetic and was seen under A47; this is a re-test of
a changed setting on the same scene, said here.

- Setting LF1b (code, FireSim `firesim/embers.py`): `Spot(..., green=mask, p_ign_green=p)`: an effective ember that
  lands on a cell where `mask` is true starts a spot fire with chance p in place of `p_ign`. Default (no mask) draws the
  same random numbers as M5 and is bit-identical. First value p = 0 (green fuel does not take an ember; stated choice).
  Reported beside it, not gating: p = 0.1 (one third of `p_ign`).
- Sandbox LF-S1 as A47 wrote it (scene, wind, seeds, 6 h), LF1 on with LF1b on, same mask (both sides of the strip
  green). Pass, fixed now (A47's three rules): (1) outside/strip burned area <= 0.25 in >= 7 of 8 seeds; (2) head
  arrival 5 km down the strip within 10 % of LF1-off (median); (3) with an all-false mask the arrival grid is
  bit-identical to M5.
- Predicted: all three pass at p = 0; at p = 0.1 rule 1 is close (about 0.2-0.4).
- If it passes, LF1 + LF1b join the combined candidate (M6) with the green mask = curing below 20 % from the A47
  Landsat maps, under the amendment that fixes M6 and its keep rule before any seven-fire run (owner's word for runs).

### A50 (6 Dec 2026, 9:10 AM ET): batch screen of missing fire variables, per cell and per house (exploration)

Seen: the owner (6 Dec, 8:45 AM ET) asked to add the variables FireSim lacks without going one by one; the plan he was
sent screens them all in one pass (this amendment), then puts the leads together into one candidate with a switch each
(step 2, which needs his word before its seven-fire run). A48's searches are running; no A50 reading has been computed
when this is written. A45 already screened roughness, wind × roughness, wind × developed, slope, hour of day, spot
origin and RH (FINDINGS-FIRE A45); they are not repeated. A49 (TG1, house-lit vegetation within veg_r) is a setting,
not a reading; the house reading below is its exposure. Nothing here runs a fire or changes M5.

Readings (FireSim `scripts/a50_screen_tables.py`; data already on this machine unless marked):
- Cells, on the A45 over/miss rows (found again by redoing A45's draw, as A48):
  - `gust_factor`: mean over the scored window of HRRR 10 m gust / 10 m speed at the cell (Fire._hrrr_at with gust share
    1 against 0). HRRR gust is a model diagnostic, not a measured gust.
  - `wind_bias`: ln(HRRR 20-ft speed / station 20-ft speed) at the cell, window mean; stations inverse-distance as the
    model reads them (ASOS 10 m ÷ 1.15, RAWS as read). The A45/A41 finding that HRRR runs about 3x the Eaton stations is
    the reason; this asks whether the excess sits where the errors are.
  - `aspect_sw`: Beers, Dress and Wensel 1966 aspect transform, cos(aspect − 225°) × sin(slope angle), from LANDFIRE
    elevation on the fire grid (grid north; the grid-to-true-north turn, a few degrees, is not applied).
  - `sun_inc` (over side only, arrival time known): cosine of the sun's incidence on the slope at the arrival minute,
    0 when the sun is down (NOAA solar position, low-accuracy form). Shade and night both read 0.
  - `road_dist`: ln(1 + d/100 m), d = distance to the nearest LANDFIRE thin non-burnable line (FireSim's road rule R1,
    `landscape.thin_barriers`).
  - Burn history (needs the owner's yes to two downloads, MTBS perimeters and USFS hazardous fuel treatments; dropped
    and stated if not): `burned_10y` = 1[an MTBS perimeter ending before ignition and within 10 years covers the cell];
    `treated_10y` = 1[a USFS hazardous-fuels activity completed before ignition and within 10 years covers the cell].
- Houses, on the A46 height tables:
  - `veg15`: share of burnable LANDFIRE fuel within 15 m of the footprint edge (footprint as a disc of the outline's
    area; 30 m fuel read on the 10 m solver grid); `cc15`: mean canopy cover there.
  - `ln_area`: ln footprint area (pre-fire outline within 15 m, else the fire's median, as A46).
  - `nonres`: 1[FEMA USA Structures OCC_CLS not Residential] for the nearest structure centroid within 10 m; `occ_none`
    marks a house with no match (read columns: OCC_CLS only; no address is read).
  - `gust_factor`, `wind_bias`, `aspect_sw`, `road_dist` at the house's cell, over the house table's wind hours.

Terms (SCREEN_A50_CELL, SCREEN_A50_HOUSE in `physlib/terms.py`), each b · reading, centred.

Method and rules, fixed now:
- Cells: A45's search (`physics/fire_a50.py --cells`), no offset, over and miss sides separately. Planted:
  `gust_factor` (over), `aspect_sw` (miss), 0.8 per sd on the fire with the largest sum p(1−p). Noise twin. Null:
  y permuted within fire (with no offset this has the law of shuffling the readings).
- Houses: A46's search (`--houses`), M5 offset and U1b offset, null = readings shuffled within fire, planted `veg15`.
- Lead: both checks pass, lowers held-out bits on ≥ 5 of 7 fires and keeps its sign on ≥ 5 of 7. A term constant on a
  fire keeps no sign there.
- Step 2 (not run here): each lead becomes one switch in a single candidate, built from published constants where one
  exists, with sandbox cases fixed before its code runs; the seven-fire run of that candidate needs the owner's word.

Predicted (fixed before any reading):
- Over side: `wind_bias` is a lead with b > 0 (over-burn where HRRR exceeds the stations most); `gust_factor` is not.
- Miss side: `aspect_sw` is a lead with b < 0 (south-west faces dry out and burn; M5 has no aspect in moisture);
  `road_dist` is not.
- `burned_10y` (if read) is a lead on the over side with b > 0 (recent scars hold less fuel than LANDFIRE says).
- Houses: `veg15` is a lead with b > 0 on both offsets; `nonres` and `ln_area` are not.

### A52 (6 Dec 2026, 10:40 AM ET): fire cycle 1 under pipeline v1.0: buckets, fix list, rehearsal, the A42 draw, the reference-outline rule and the keep rule, before any M6 run or A42 data

Seen: the owner's adoption of the model development pipeline v1.0 (6 Dec 2026, standing rule 10; CHI docs/library);
every FINDINGS-FIRE entry through A51; A48's partial result as relayed by the FireSim thread (over side: one global
curing ≥ 20 % line is the only lead; missed-cell and house searches still running); A50's protocol and code (not run);
the A52 step 0 outline check below (DEV fires only). No A42 pool list, draw, building point, perimeter or raster has been
made or opened by anyone: the FireSim thread confirmed no file in gridzip-lab or FireSim carries seed 20261201.
Written in the thread "Run fire cycle 1 triage", which owns this plan; the FireSim thread owns THE-COW runs and code.

**1. Buckets (logged in the CHI test ledger).**
- DEV (spent, free for tuning, rehearsal and compressor): the four calibration fires (Camp, Tubbs, Marshall, East
  Troublesome) and the five A36 blind fires that ran (Almeda, Lahaina AM+PM, Smokehouse Creek, Eaton, Palisades).
  Chimney Tops 2 never ran and was never read; it stays out of every set (no pre-fire LANDFIRE 1.4.0).
- TEST: the A42 set (10 fires, drawn by section 4 below). Looks used: 0 of 2. This cycle spends look 1.
- SEALED: a second set of 10 fires drawn in the same step as A42 (section 4), read once by a frozen release before any
  buyer-facing or public fire claim. Never read during development.

**2. Cycle-1 fixes (at most 8; each behind an off switch with off bit-identical to M5, each with a sandbox case in
FireSim `sandbox/CASES.md` whose answer is fixed before its code runs).**
| id | fix | from | sandbox | state now |
|---|---|---|---|---|
| F1 | TG1: a lit house lights burnable cells within 15 m | A49; NFPA/IBHS zones | TG-S1 | passed 4/4 |
| F2 | C1: herbaceous spread × the CSIRO curing coefficient φC (0 below 20 % curing; 1.036 / (1 + 103.989 e^(−0.0996 (C − 20))) above; Cruz et al. 2015 via CSIRO SPARK model library), curing from the A47 pre-fire Landsat maps, plus LF1b (embers do not light cells with C < 20 %) | A47, A48 over-side lead, A51's edge creep | LF-S2 | rule fixed here, not built |
| F3 | CR1: torching canopy within 100 m of a house adds to its ember exposure | A46 canopy_ring (7/7 held-out, 5/7 sign, every pass) | CR-S1 | rule fixed here, not built |
| F4 | S2: house loss probability calibrated, not one share | A34/A36: flat rate beats M5's house part on 3 of 4 calibration and 3 of 3 scored blind fires | CAL-S1 | rule fixed here, not built |
| F5, F6 | at most two A50 leads (cell or house), each with a published form | A50 | own case, written before its code | wait for A50 |
| D1 | R-QA: the reference-outline rule (section 5) in every scorer | A52 step 0 | REF-S1 regression | data-path fix: no run of its own |
Out of cycle 1, with reasons on record: U1/U1b (A44 real fires), N1 (A41), LF1 alone (A47) and LF1b alone (A51: both
fail their sandboxes and re-enter only inside F2), IG1 (A47, IG-S1 failed), W3 and upper-wind embers, the Cruz crown rate.
Research only, no fix this cycle: the growth-rate lead of step 0 (model area grows too fast relative to the map
through the first day; section 6 of the findings) and Almeda's all-or-nothing ignition. Each becomes a sandbox case
for cycle 2 once a cause is named.

**3. Integrate and rehearse.**
- M6 = M5 + every fix whose sandbox passed, switches on. Rerun every case in `sandbox/CASES.md` with all switches on and
  with all off (off must equal M5 bit for bit on every case that has an M5 answer).
- Rehearsal on three DEV fires, chosen now for cost and spread of regime: Marshall (grass into suburbs), Almeda (town
  ignition, overshoot) and East Troublesome (timber, undershoot). M6 at 8 seeds; M6 with each fix off in turn at 4 seeds
  (seeds 0-3); scored by the A41 scorer with D1. The compressor (A45 cell search, A46 house search) is rerun on M6's
  errors to check the miss list shrinks.
- Stop rule (no TEST look if any holds): M6's pooled house bits (population B) on the three fires exceed M5's; or median
  Jaccard over clean outlines (section 5) falls by more than 0.01; or any fire's |ln area ratio| at its clean outlines
  grows by more than ln 1.25. A fix whose removal improves rehearsal house bits by ≥ 0.005 bits per building or median
  Jaccard by ≥ 0.01 is dropped from the frozen candidate before stage 4; this is the only use of the ablation.
- Short runs, by day, CPU. The owner's word is needed before the rehearsal runs, as for every fire run.

**4. The A42 draw, made concrete (A42 leaves the stratification open; this fixes it before any pool list exists).**
- Pool, from the USGS release's per-fire summary table (doi.org/10.5066/P1QX6UXD), reading only fire identifier, name,
  ignition date, state and destroyed count: destroyed ≥ 50; ignition on or after 2016-08-23 (HRRR archive start, which
  also gives pre-fire LANDFIRE 2014/2016 fuels) and before the release's end; not one of section 1's ten fires (matched
  by name and year; matches listed). The pool is written to `physics/fire/A42_POOL.csv`, sorted by the release's fire
  identifier, and committed before anything else of those fires is downloaded.
- Draw: `rng = numpy.random.default_rng(20261201)`; `perm = rng.permutation(len(pool))`. TEST = the first 10 of `perm`;
  if fewer than 3 are outside California and the pool has more, the latest-drawn California fires in TEST are swapped,
  one for one, for the earliest non-California fires after position 10 in `perm` until TEST has 3 (or the pool runs
  out). SEALED = the next 10 fires of `perm` not in TEST, with the same swap rule. Script: FireSim `scripts/a42_draw.py`
  (written in the cloud; run where the release lives, THE-COW). Output `physics/fire/A42_DRAW.json` (pool hash, perm,
  TEST, SEALED, swaps) is committed in the same commit as the pool.
- After the draw, TEST data may be downloaded and prepared under A37/A38's input rules only after M6's FREEZE.json is
  pushed; SEALED data is not downloaded until a release claim needs it.

**5. The reference-outline rule R-QA (D1), applied to DEV rescoring and the TEST look alike.**
- An outline is usable only if no other outline of the fire (any source) lies within 0.05 h of its time stamp with an
  area more than 10 % different, and its area is not more than 10 % below any earlier-stamped outline of the fire.
  FEDS outlines keep A19's VIIRS-pass time.
- Jaccard and area ratio are read at every usable outline in the A38 window and averaged per fire (not the last one).
  A fire with no usable outline in the window reads "area not scored" for G3 and the Jaccard parts of the keep rule;
  its house scores stand.
- The A36 blind verdict is not rescored as a blind result (those fires are spent); a DEV rescore under R-QA is reported
  beside it as exploration.

**6. Keep rule for the one TEST look (M6 frozen vs M5 frozen on the A42 TEST fires, 8 seeds each, A38 run rules, R-QA
scoring; written before any M6 run).**
- K1: pooled bits per building (population B) of M6 below M5's, and lower on at least two-thirds of the scored TEST
  fires.
- K2: median over fires of mean usable-outline Jaccard not lower than M5's by more than 0.01.
- K3 (reported, not required): median |ln area ratio| at usable outlines, M6 against M5.
- The bundle is kept if K1 and K2 hold. Per fix: only fixes the rehearsal left unclear (ablation change under the
  section 3 thresholds) are ablated at the look, at 4 seeds; such a fix is kept if M6 without it is worse on K1's
  pooled bits by ≥ 0.005 bits per building. Other fixes keep their rehearsal verdict.
- The section 5 gate G1-G5 is read and reported unchanged; "passes" in any public sense needs all of G1-G5 on TEST and
  then the SEALED read.
- Predicted now: K1 holds (F4 alone should pull M6 toward the base rate where M5 is overconfident); K2 holds (no fix
  aims at reach, so Jaccard moves by less than 0.02); G1 and G2 uncertain; G3 fails (median Jaccard below 0.51);
  overall gate: fail.

**7. Step 0 result (exploration, DEV only).** See FINDINGS-FIRE "A52 step 0". Terms REF_A52 in `physlib/terms.py`;
code `physics/fire_a52.py`; chart project files wildfire/40.

### A52b (6 Dec 2026, 9:50 AM ET): Nuns 2017 beside Tubbs, and the destroyed count, after the draw and before any TEST data is opened

Seen: the A42 draw (7763611: pool 79, no swaps; TEST Selman, Four County, CR630 E, Woolsey, SCU Lightning, Fawn, Nuns,
Road 739, Pearl Hill, Echo Mtn; SEALED Glass, Lilac 5, CZU, Cascade, Rhea, Perryton, Bootleg, Ford Corkscrew, Helena,
Wall). Only names, dates, states and counts. No TEST or SEALED building point, perimeter or raster has been opened.
- **Destroyed count** for the pool filter was Direct_Dest_Bldgs + Indirect_Dest_Bldgs (the table has no single column;
  population B as A3). Recorded as the draw's reading; the draw stands.
- **Nuns (TEST) burned in the same Oct 2017 wind event as Tubbs (DEV) and meets Tubbs in Sonoma County.** Nuns stays in
  TEST (section 1: no fire changes set). Its scoring excludes what Tubbs can explain: buildings inside the Tubbs final
  perimeter used by A41 (DEV data, already open) are dropped from Nuns's populations A and B, and cells inside that
  perimeter are masked from both the model and the map before Nuns's Jaccard and area ratio. The counts dropped are
  reported. Nuns runs its own ignition, box and weather by A37/A38; a Tubbs ignition is not added. The shared weather
  event, on which M5 and M6 were tuned through Tubbs, is disclosed beside Nuns's result and Nuns is also reported
  left out of K1 and K2 (a second reading, not the rule).

### A52c (6 Dec 2026, 10:35 AM ET): F5 and F6 after A48 and A50, before any F5 code

Seen: FINDINGS-FIRE A48 and A50 (FireSim thread's summary). Two leads: curing below 20 % on the over side (one global
line as good as per type: F2 stands as designed) and canopy cover within 15 m of a house (held out 7/7, sign 5/7, on
both offsets). Nulls: gusts, HRRR vs stations, aspect, road distance, building type and size, MTBS/USFS history.
- **F5 = CC15**, a separate fix from CR1 (CR-S1's rule was already fixed and running; CR1 stays 30-100 m). Form and
  sandbox CC-S1 in FireSim `sandbox/CASES.md` (fixed before code). It joins the rehearsal and ablations like F1-F4.
- **F6 is empty** this cycle. The two missing-data flags (no greenness on town cells, no USA Structures match) become
  report labels, not model inputs.
- Cycle 1 therefore carries F1-F5 and D1; nothing else in section 3, 4 or 6 changes.

### A52d (6 Dec 2026, 4:55 PM ET): which fires S2 (F4) is fitted on, before any rehearsal score

Seen: the owner's "go rehearsal" (4:49 PM ET); stage 2 regression (FireSim 67db5fa). No rehearsal run has finished.
- **Rule reading (decides the stop and drop rules):** S2 fitted leave-one-fire-out on the three rehearsal fires using
  **M6's own** lit shares (fit on two, score the third), as A52 section 2 says. M5 in the comparison keeps S1 (s 0.7121).
- **Second reading (reported, decides nothing in stage 3):** S2 fitted on the saved **M5** lit shares of every DEV fire
  with a damage record except the scored one (up to six fires), applied to M6's lit shares.
- **Frozen candidate's S2 (stage 4):** the second reading's pooled fit (all DEV fires with records, M5 lit shares) if
  its rehearsal held-out bits are lower than the rule reading's on at least 2 of 3 fires; otherwise the pooled fit on
  the three rehearsal fires' M6 lit shares. Whichever is chosen is written into FREEZE.json with its fit values.

### A52e (7 Dec 2026, 10:25 PM ET): candidate M6b after the rehearsal stop, rules before any further score or run

Seen: the A52 rehearsal score (FINDINGS-FIRE "A52 rehearsal", FireSim 6a3f893). M6 stopped. Curing (F2) caused the spread
loss. S2 fitted on two fires was unstable, and the second reading (S2 fitted on M5 lit shares of the other DEV fires)
beat M5 on pooled house bits (0.540 vs 0.593). Seen and disclosed: the M6-minus-curing ablation (= M5 + TG1 + CR1) at
seeds 0-3 under the A52d rule-reading S2 (Marshall 0.479, East Troublesome 0.538, Almeda as in TABLE.md; Jaccard
0.451, 0.382 and Almeda's). Not yet seen: any score of M5 + TG1 + CR1 under the second-reading S2.
- **M6b** = M5 + F1 (TG1) + F3 (CR1) + F4 in its second-reading form: S2 fitted on the saved M5 lit shares of every DEV
  fire with a damage record except the scored one, applied to the candidate's lit shares. The frozen S2 is the pooled
  fit on all seven such fires, (a, b, c) = (−0.877, 0.190, −0.892) per A52d. F2 and D1's scorer change: F2 out; D1 stays.
- **Runs (owner's word needed):** seeds 4-7 of M6-minus-curing on Marshall, East Troublesome and Almeda (12 runs, the
  A52 run.sh flags without --curing). With the existing seeds 0-3 that makes M6b at 8 seeds.
- **Stop rule (unchanged form):** compared with M5 (S1): pooled house bits higher; or median Jaccard lower by more than
  0.01; or any fire's |ln area ratio| larger by more than ln 1.25.
- **Drop rule:** two scoring-only comparisons, so no new runs. TG1 + CR1 together: M6b against M5 with the same S2 (M5's
  own lit shares). The pair is dropped if M5 + S2 is better on pooled house bits by at least 0.005. S2: M6b against
  M6b with S1; S2 is dropped if S1 is better by at least 0.005. If the pair is dropped and S2 kept, the candidate is
  M5 + S2 (scoring only) and needs no new freeze run.
- **Freeze and look:** if the stop rule does not hold, M6b (or what survives the drop rule) is frozen under A52 section
  4 and goes to the A42 TEST look under A52 section 6's keep rule, unchanged. That is look 1 of 2.
- **Predicted now:** stop rule does not hold (spread equals M5's within the Jaccard limit; house bits under M5's);
  the TG1 + CR1 pair is kept by a small margin (under 0.01 bits); S2 is kept.

### A53 (7 Dec 2026, 11:20 PM ET): cycle 1 closed with nothing kept; cycle 2 opens at triage

The owner chose "Close cycle 1, start cycle 2" on the decision card (7 Dec 2026, 11:16 PM ET). **A52e is withdrawn
unrun**: no M6b seed runs, and nothing is scored under it.
- **Stage 6 decision.** No cycle-1 fix is kept. M5 stays the current model. A42 TEST looks used: 0 of 2. SEALED unread.
  F1 (TG1) and F3 (CR1) carry into cycle 2 as built fixes with passed sandboxes and small rehearsal gains (−0.030 and
  −0.025 bits). F2 (curing) is out until its input map is checked. F4 returns in a new form (below). F5 (CC15) stays
  out (CC-S1 failed). D1 (R-QA) stays in every scorer.
- **Misses that become regression cases (stage 6 rule):**
  - RG-ET1 (real DEV, no new run): a curing map on East Troublesome must not move M5's usable-outline area ratio by
    more than ×1.25 when only GR/GS cells change. A52 failed it at 0.44 → 0.25.
  - RG-ALM1: the same for Almeda (A52: 1.85 → 0.56).
  - RG-CAL1: a house calibration must not lower any DEV fire's AUC by more than 0.05 against S1. A52's rule-reading S2
    failed it on Marshall (0.88 → 0.46).
- **Cycle-2 triage (stage 0, DEV only, no fire runs):**
  1. Curing map check. Compare the A47 Landsat curing on GR/GS cells with an independent herbaceous reading for each
     DEV fire's date (NFDRS live herbaceous moisture or the nearest RAWS/WIMS value; source to be opened and its
     licence checked first). Split the disagreement by cell mix (grass-model cells with shrub or tree cover).
  2. House calibration. Fit S2 on every DEV fire with a damage record. Read the fit's stability across
     leave-one-fire-out folds, and how it depends on the number of fires.
  3. Yard trees. Find an open canopy-height or tree-cover map that sees trees inside LANDFIRE town cells (FBFM 91), and
     check it against the A50 cc15 lead.
  4. Growth rate (A52 step 0). Read the area-over-time error on every usable outline after D1.
  Each lead found becomes a fix with its own sandbox case written before its code. Cycle 2's rules, candidate and
  keep rule are written in their own amendment before any run.

### A54 (8 Dec 2026, 12:30 AM ET): cycle-2 triage reads 2, 3b and 4 on saved runs, lead rules before any computation

Seen: A53; FINDINGS "A52 rehearsal" (d15ef24); A52 step 0 (growth ~t^0.64 on usable outlines); A50 cc15 lead. These
are DEV-only reads of saved M5 runs. No fire run happens, and no A42 TEST or SEALED data is opened. Each read runs on the
owner's machine, by day, on the owner's word.
- **Read 2, S2 on all DEV fires.** Fires: every DEV fire with a damage record and saved M5 8-seed lit shares (Camp,
  Tubbs, Marshall, East Troublesome, Almeda, Eaton, Palisades; Lahaina and Smokehouse Creek if their records match
  population B). S2 as A52 fixed it (a, b, c; d to the nearest burnable non-urban cell), leave-one-fire-out. Report:
  per-fold a, b, c; held-out bits and AUC per fire against S1 (s refit on the training folds); a learning curve
  (pooled fit on 3, 5 and all fires, every subset of that size, median and range of c). **S2 is a lead for cycle 2**
  if (i) held-out bits beat S1 on at least two-thirds of the fires, (ii) RG-CAL1 holds (no fire's AUC is more than
  0.05 below S1's), and (iii) the sign of c is the same in every fold. Otherwise the house calibration stays S1.
- **Read 4, growth rate.** On every R-QA-usable outline of every DEV fire: ln(model area / mapped area) against
  ln(hours since ignition), with the M5 8-seed median area. Fit a slope per fire and a pooled slope with fire
  intercepts. **Growth error is a lead** if the pooled slope differs from 0 by more than twice its fire-cluster
  bootstrap SE, and the per-fire slope has that sign on at least two-thirds of the fires with two or more usable
  outlines. The step-0 reading (~t^0.64, 3 of 4 fires) is said here as seen.
- **Read 3b, yard trees (TCC).** Only after the owner's word on the download. USFS Tree Canopy Cover, Science version,
  for the year before each DEV fire, clipped to each fire box. House reading: mean TCC over FBFM 91 cells in the
  0-15 m and 15-30 m edge rings (ring 30-100 m beside them, as canopy_ring). The A46/A50 house search on the M5 offset,
  with the usual planted check and readings null. **TCC is a lead** if its 0-15 m term saves held-out bits on at least
  5 of 7 fires with the same sign on at least 5, matching cc15's rule. It is reported beside cc15 (LANDFIRE CC) and
  with both together.
- Predictions, written before any read: read 2 is a lead, with c negative in every fold; read 4 is a lead with a
  positive slope (the model grows too fast); read 3b is a lead with a positive sign, and it absorbs most of cc15.

### A55 (8 Dec 2026, 7:50 AM ET): cycle 2 fix list, sandbox rules, rehearsal and keep rule, before any cycle-2 code

Seen: A53 and every A54 result (FINDINGS-FIRE "A54", "A54 read 3b"). No A42 data has been opened; looks used 0 of 2.
Triage outcome:
- No new lead from S2 on all fires, growth rate or USFS TCC.
- cc15 (LANDFIRE canopy within 15 m) is still the one house lead. TCC absorbs none of it, so it points to wildland or
  treed-edge canopy, not yard trees.
- S2's gain on all fires came from the overall loss level, not from ranking.
- The curing map's fault is unexplained until the FEMS check runs.

**Fixes (each off = bit-identical to M5; sandbox answers fixed below before code):**
| id | fix | sandbox | note |
|---|---|---|---|
| F1 | TG1 (built) | TG-S1 passed | rehearsal gain −0.030 bits (A52) |
| F3 | CR1 (built) | CR-S1 passed | rehearsal gain −0.025 bits under S2; would drop under S1 |
| F4b | S1 refit: one loss share s, fitted by maximum likelihood on all seven DEV fires with damage records, each fire weighted equally (A35's method on more fires) | CAL-S2 | scoring only; replaces S2, whose gain A54 traced to level |
| F5b | CC30: a canopy cell (CBD > 0) whose 30 m footprint edge is within 15 m of a house, burning as passive or active crown fire, enters the house's flame and radiation exposure with its crown fireline intensity (Byram, as FireSim computes for crown cells) instead of its surface intensity | CC-S2 | the A54 question: why cc15 holds on real fires when CC-S1 (10 m cells) showed nothing |
| F2b | curing with a corrected map: enters only if the FEMS fuel-moisture check names a map fault and a correction, under its own amendment with RG-ET1 and RG-ALM1 as its sandbox | RG-ET1, RG-ALM1 | slot held; out if the check is not done in this cycle |
Out: F5 CC15 (CC-S1 failed), S2 (RG-CAL1 failed on all-fire fit), U1/U1b, N1, IG1.

**New sandbox cases (FireSim sandbox/CASES.md, same rules):**
- CAL-S2: six synthetic fires (seeds 40-45) with houses lost at a planted single share s = 0.55 given lit; the fit
  must recover s within 0.02, and F4b off = S1 with s 0.7121 exactly.
- CC-S2 "30 m canopy edge": TG-S1's 20 m block, laid out on 30 m fuel cells (the solver's 10 m grid splitting each
  30 m cell 3 × 3, as on real fires). Upwind of every second house column is one 30 m column of TU5 (CBH 2 m, CBD 0.15)
  whose edge is 5 m from the houses; the other columns have GR1 there. Embers on, TG1 off, 8 seeds. Pass if (1) with
  CC30 off, houses lost in the canopy columns over the grass columns is below 1.2 (the gap is real in M5 at 30 m;
  if it is ≥ 1.2, CC30 has no gap to fill and stays out without a further run); (2) with CC30 on, the ratio is 1.2
  to 4; (3) CC30 on equals off within 2 % when CBH is 20 m (no crown fire). Predicted: (1) holds near 1.0, (2) holds near 1.6.

**Integrate and rehearse:** as A52 section 3 and A52's stop rule. Same three DEV fires (Marshall, Almeda, East
Troublesome), and every fix off in turn at 4 seeds (F4b by scoring). The regression cases RG-ET1, RG-ALM1 and RG-CAL1
must pass. Since the curing map is not used, RG-ET1 and RG-ALM1 pass trivially.
**Keep rule for the A42 look (unchanged):** A52 section 6 K1 and K2, with M5 under S1 as the baseline.
**Predicted now:** CC-S2 passes. The rehearsal does not stop: house bits fall through F4b's level and F5b, and spread
is unchanged without curing. The candidate is M5 + F1 + F3 + F4b + F5b.

### A55 addendum (8 Dec 2026, after CAL-S2 and CC-S2, before any rehearsal seed)

Sandbox results from the FireSim thread (FireSim sandbox/REPORT):
- CAL-S2 PASS: the one-share refit recovers s = 0.555 against the planted 0.55, and F4b off reproduces S1 exactly.
- CC-S2: rule 1 reads 1.00 only because the scene is saturated. In code, CC30 equals M5: the house flame step uses fli = i_final, which already carries crown intensity. CC30 adds nothing that M5 lacks, so F5b is out and CC30 is not coded.
- cc15 (LANDFIRE canopy within 15 m) stays the steady house lead but has no mechanism yet. It moves to cycle 3 as unexplained (candidates: defensible space, suppression access).
- F2b curing stays out of cycle 2 unless the FEMS check lands first (needs Kyle's FEMS account).

Cycle-2 candidate, frozen here: **M6c = M5 + TG1 + CR1 + F4b** (s refit on all seven DEV fires at scoring).
Rehearsal: Marshall, Almeda, East Troublesome; M6c at 8 seeds; TG1 off and CR1 off at 4 seeds each; F4b on/off at scoring only.
Scored under the A52 stop and drop rules plus RG-ET1, RG-ALM1 and RG-CAL1, against M5 with S1. Keep rule K1/K2 unchanged. The rehearsal needs Kyle's word before any seed.

### A56 (8 Dec 2026, 12:45 PM ET): cycle 2 closed, nothing kept; cycle 3 triage list (written after the A55 rehearsal score, before any cycle-3 run)

What was seen: the A55 rehearsal (FINDINGS-FIRE "A55 rehearsal", FireSim 616021d) stopped on house bits, M6c 0.6018 against M5 0.5927.
Spread held within every limit once curing was out. A42 TEST stays unopened (looks 0 of 2); SEALED is unread.

Decisions under rule 10 step 6:
- M5 with S1 (s = 0.7121) stays the fire model. Nothing from cycle 2 is kept.
- TG1 and CR1 have now worsened house bits on two rehearsals (A52 and A55), so both are retired. A new version would need a new mechanism, not a re-run.
- F4b passed the drop rule in M6c (+0.0040, under 0.005), but on M5's own runs it is worse than S1 (0.5953 against 0.5927). It undercounts Marshall (798 expected against 1,196 lost), so it is not carried.
- New regression case, RG-SEED1: every house-bits comparison is paired at equal seed counts. The fixed reading is 4 against 8 seeds of M6c, which moves house bits by 0.029, more than any cycle-2 fix. A rule written for cycle 3 must state its seed count.

Cycle 3 triage list (DEV only; exploration reads first, nothing on TEST):
1. Ensemble noise in house probability. Score the saved M5 runs with the lit share smoothed (for example a beta prior or a spatial kernel) and with 16 seeds against 8. This is a data-path fix: if it pays, it rides in the next candidate.
2. Almeda's inverted house ranking (AUC 0.41-0.45 in every variant). Run a compressor search on Almeda's house misses (which destroyed houses the model rates low). Rules and terms are to be written before the read.
3. Per-fire house share. Find what sets the best s on each of the seven DEV fires (house density, wind, suppression, town ignition). There are only 7 points, so this is a lead search, not a fit.
4. cc15 mechanism (from A55 addendum): defensible space or suppression access.
5. Curing (F2b) only if the FEMS check lands.
Keep rule K1/K2 for the eventual A42 look is unchanged.
- Note (8 Dec, 12:40 PM ET): Kyle moved fire to the rule-10 fast loop (FireSim docs/FAST-LOOP.md, 1cf8d20). The A56 list above is worked as fast-loop fixes, each with a log line there instead of its own amendment. RG-SEED1 applies to every fast-loop comparison. The A42 look and keep rule K1/K2 are unchanged.

### A57 (10 Dec 2026, 9:20 AM ET): corridor compressor search on house misses, rules before any read

Step 2 of the fast-loop order (FireSim docs/FAST-LOOP.md 470922b: research, compressor, sandbox, then real fires). The
lead comes from FL0: on Almeda, burned houses follow I-5 and Bear Creek on the valley floor while the model's share is flat.
Before anything is built, the question is whether the corridor carries house loss the model misses on fires other than Almeda.

- Data: saved M5 runs (8 seeds, S1 s = 0.7121) for all seven DEV fires, scoring only, no new runs. Rows are 250 m cells
  (>= 5 scored houses, reached by the model or the record). r = real share destroyed - modelled share.
- Terms: physlib FIRE_CORRIDOR (road_near, stream_near, valley_floor, ln_road, ln_stream, road_downwind, stream_downwind,
  valley_x_stream) searched together with FIRE_HOUSE_DENS (contrast, dens100, cell_n, spacing, exposure, dens_x_model),
  so that a corridor term has to beat density and contrast. Inputs: TIGER 2023 primary roads, GNIS-named NHD flowlines,
  HAND from LANDFIRE's 30 m DEM (D8 channel >= 30 km2), and the first-12 h mean HRRR wind at the ignition point.
  The two wind-alignment terms are left out if any fire lacks an HRRR file.
- Folds: leave one fire out (7 folds).
- **Lead rule:** a corridor term is a lead if (1) it is in the pooled winner, (2) the engine reports that the winner
  transfers across the folds, and (3) its slope has the same sign in at least 5 of 7 single-fire fits (term plus a level
  per fire). Named without (2) or (3) = Almeda-only, and it is not built as a switch.
- Read beside it, not deciding: the same search on Almeda alone and with Almeda left out.
- **Planted check (before the real read, same cell table):** add 0.15 x stream_near (centred) to r. Pass = stream_near or
  valley_x_stream is named. **Noise twin:** shuffle every corridor input across cells inside each fire. Pass = no
  corridor term is named. If either check fails, the real read is not reported as a lead or a null.
- Prediction (written now): road_near or valley_x_stream is named pooled but does not transfer. Almeda dominates, and
  Camp and Tubbs runs carry no corridor (Camp burned across a ridge town, Tubbs ran over US-101 into Coffey Park).
- Script: FireSim scripts/fl7_corridor.py. Output: results/fl7_corridor/score.json. Run on THE-COW CPU, minutes.
- A57a (10 Dec, 9:45 AM ET, before any real read): on made-up cells (residual sd 0.12) a fixed +0.15 x stream_near was too weak to be named (its sd is about 0.03). The planted check now scales stream_near to half the residual sd of the real cell table. Self-test (FireSim scripts/fl7_corridor.py --selftest) passes 4/4: planted named, noise twin silent, no lead on null cells, and a lead found when planted in every fire. Nothing else is changed.
- A57 read (FireSim 936f4b3) is INVALID: the noise twin named contrast and valley_floor. Shuffling inside each fire keeps each fire's mean HAND, so a term can act as a per-fire offset (the group fault Protocol 37 describes). Also, a script bug left HRRR blank on all seven fires: the ignition point was offset by the grid corner. The alignment terms were dropped. Neither result is reported as a lead or a null.
- A57b (10 Dec, 12:20 PM ET, written after the invalid A57 read and before the rerun): the residual and every term are taken within fire (fire means removed), and the HRRR point is fixed. Lead rule, planted check and noise twin are unchanged. A fifth self-test check plants per-fire offsets tied to the valley floor. It fails under the A57 design and passes under A57b (FireSim scripts/fl7_corridor.py). This is a post-hoc rerun of one search, labelled as such.

### A58 (10 Dec 2026, 12:50 PM ET): AG1 green-farmland compressor step, rules before any read

The FireSim thread's step 1 research and FL8 diagnostic found that Almeda's escaped seeds pass the 11 km² final area in 2-4 h, burning 24 km² of farmland in the first 6 h. The A47 map shows irrigated valley fields green. Its COR-S2 sandbox (FireSim 5ce9603) shows green fields holding a corridor fire. Before the AG1 switch is run on real fires, the question here is whether green farmland is where M5 over-burns, on more fires than Almeda.

- Rows: A48's over-side cells (M5 saved runs, 8 seeds, at most 10,000 (cell, seed) rows per fire, all seven DEV fires). y = 1 means the seed burned a cell the mapped outline does not hold. FireSim scripts/ag1_tables.py finds the same rows again and adds ag, ag_green, ring_ag_green, path_ag_green and path_ag (definitions in its docstring; LANDFIRE 2016 EVT Agricultural, A47 curing < 0.20).
- Search: physics/fire_ag1.py, the A45 method (Bernoulli code, fire constants, within-fire null, block bootstrap, held-out bits by fire), library AG1_CELL = A48 greenness terms plus the five AG1 terms.
- Checks: planted ag_green at +0.8 per sd on the fire with the largest p(1-p). This needs a fire with green farmland; if no fire has ag_green variance, the check is reported as not possible and no lead can be read. Noise twin as A45.
- **Lead rule (A45):** an AG1 term lowers held-out bits on at least 5 of 7 fires and keeps its sign on at least 5 of 7, with both checks passing. Named without the lead rule means Almeda (or Camp) only. That still allows an issue-specific switch under Kyle's order, but it is not a cross-fire result.
- **Prediction:** ag_green or path_ag_green is named with b > 0 (green farmland over-burned) but is not a lead, because only Almeda and Camp have much irrigated farmland. path_ag (any farmland) is weaker than path_ag_green.
- A58a (10 Dec, 1:05 PM ET, before any read): the compressor thread's tiled check (physlib.causal.blocked, gridzip-lab Protocol 38) is added, because over-side rows are map neighbours and the A45 within-fire null is optimistic. The same rows are tiled 36 per fire and screened with scan.screen(order, shift=True). An AG1 lead must also have fam_p <= 0.05 on the tiled screen, with the search's sign. ag1_tables.py adds the cell centre (cx, cy) for this; no term reads it.
- A58b (10 Dec, 1:25 PM ET, before any real read): a dry run of physics/fire_ag1.py on made-up tables of pure noise (7 fires, 1,500 rows each, y independent of every reading) passed both checks and still returned three A45 "leads": curing (held-out lower on 5/7, sign 5/7), ag_green (5/7, 6/7) and path_ag (5/7, 5/7). The pooled winner was empty and no term was named. The A45 lead rule alone (lowers held-out bits and keeps its sign on 5 of 7) is met by chance far too often: with no effect, same sign on >= 5 of 7 has probability about 0.45. For A58 a lead now needs all three of: named (in the pooled winner, with bootstrap >= 0.5 and bits above the null maximum), the A45 rule, and the A58a tiled check. **Consequence for earlier reads:** leads counted under the A45 rule alone (A45, A46, A48, A50, for example canopy_ring, g_none and the curing line) should be rechecked for "named" before they are trusted. Logged in FINDINGS-FIRE.

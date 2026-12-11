# Findings FIRE-1 (running record; rules in PROTOCOL-FIRE.md)

## 1. Planted-mechanism checks (amendment A4), 23 Nov 2026

FireSim `5f00fe0`, `python physics/fire_planted.py`, result `results/physics/fire_planted.json`, chart
`physics/figures/fire_planted.png`. Twelve made-up landscapes (seeds 20-31), about 1,500 arrival-time readings per
case, noise sd 0.05 in log time.

| switched off | winner | holds in hold-out both ways | verdict under A4 |
|---|---|---|---|
| slope | `slope_run` (5.25 to 4.97 bits per reading) | yes | **PASS** |
| crown fire | `canopy`, `shelter`, `slope_run` (7.44 to 5.88) | yes | **FAIL**: the crown-fire term is not chosen; a slope term is |
| canopy sheltering | `wind_run`, `shelter`, `canopy`, `crown_fuel` (6.38 to 5.94) | no (one way only) | **FAIL**: sheltering is named, but with crown-fire and shape terms beside it |
| nothing (twin) | no term | - | **PASS**: silent on a model with nothing missing |

What this allows on real fires, and what it does not:
- A missing slope response can be named from arrival times, and the search stays silent when nothing is missing.
- A miss under forest canopy is detected (it is the first term chosen in both canopy cases, and worth 1.3 and 0.2
  bits per reading), but the search **cannot tell crown fire from wind sheltering**, and in the crown case it also
  credits slope, which was not touched. On real fires a canopy term may be read only as "something under canopy",
  never as crown fire or sheltering specifically, and a slope term found together with a canopy term is not read.
- Why, as far as these runs show: the three canopy terms are averages along a straight line and are strongly
  correlated on these landscapes (low canopy is a subset of any canopy; sheltering is cover times a constant), and
  crown fire acts through a threshold on the surface fire, which a path average cannot express. A sharper vocabulary
  (a crown term built from the candidate's own surface intensity against the canopy base height) is the candidate
  fix; it needs a new amendment and fresh seeds before it is scored.
- Embers and house-to-house spread have not had this check; they get it when they exist.

## Camp 2018, first real-fire runs (23 Nov 2026; calibration fire, nothing here is validated)

Protocol A5 and A6. FireSim `scripts/run_fire.py`, results and maps in FireSim `results/camp_2018/`. One seed each,
ember and house numbers are the uncalibrated starting guesses. Building record: USGS points, 29,948, of which 16,493
burned. "Bits" is per building with one seed (probabilities 0 or 1, clipped to 0.005 and 0.995); the fire's own
burned share would cost 0.99 bits, so every run below is still worse than knowing only that share.

| run | wind | burned at 21 h (mapped 376 km2) | Jaccard 9.45 h | Jaccard 21 h | AUC | bits | houses lit | wall time |
|---|---|---|---|---|---|---|---|---|
| M1 spread only | stations (A5) | 61 | 0.01 | 0.16 | 0.51 | 4.10 | 918 | 4 min |
| M3 embers + houses | stations (A5) | 332 | 0.03 | 0.26 | 0.52 | 3.96 | 4,552 | 37 min |
| M1 | HRRR, gust share 0 | 124 | 0.12 | 0.31 | 0.53 | 3.99 | 1,514 | 7 min |
| M1 | HRRR, gust share 0.5 | 158 | 0.28 | 0.35 | 0.55 | 3.79 | 2,795 | 10 min |
| M3 | HRRR, gust share 0 | 381 | 0.33 | 0.52 | 0.68 | 2.56 | 12,586 | 53 min |
| M3 | HRRR, gust share 0.5 | 922 | 0.32 | 0.35 | 0.69 | 2.31 | 19,166 | 131 min |

Jaccard is against the NASA FEDS satellite perimeters. The GeoMAC outline stamped 3.35 h is left out (A6).

- Station wind fails: the fire runs south-southwest and far too slowly. HRRR wind turns it west through Paradise.
  HRRR against the canyon station (Jarbo Gap): speed ratio 0.91, direction +1 degree.
- Spread only stops at the east edge of Paradise: the town is non-burnable fuel and houses light only by flame.
  Embers and house-to-house spread carry it through. Share of house ignitions with gust share 0: flame 68 %,
  neighbour 30 %, ember 2 %.
- Gust share 0 matches area and overlap at 21 h but is slow at 9 h, sits too far south, and misses the north-west
  lobe toward Chico. Gust share 0.5 is right at 3 h and then burns 2.5 times the mapped area.
- A6's rule for the gust share (lower bits per building) picks 0.5, by 2.31 to 2.56. That rule was badly made: with
  one seed every probability is 0 or 1, so the score rewards burning more houses whatever else burns. It is recorded
  here as picked, and it is not carried forward: amendment A7 replaces it before any further run.
- To inspect: straight-edged wedge shapes in the south-west of the gust 0.5 run (spot fires spreading as separate
  patches; the 600 m wind lattice or the solver's band may set the edges).
- Wedge shapes inspected (FireSim results/camp_2018/camp_M3_24h_hrrr_g05_s1/sw_corner_fuel.png): they are fields
  bounded by LANDFIRE road lines, one 30 m non-burnable cell wide. Surface spread cannot cross a cell, so each field
  burns only when an ember lands in it. Neither the wind lattice nor the band makes them. Amendment A8 adds a
  road-crossing rule to test.

### After the incremental band (24 Nov 2026, FireSim 12f61ec; calibration, uncalibrated priors, gust share 0)

| run | seeds | wall time | km2 at 21 h (mapped 376) | Jaccard at 21 h | bits per building (own rate 0.99) | AUC | A7 score |
|---|---|---|---|---|---|---|---|
| camp_M3_24h_hrrr_g0_s1_v2 | 1 | 25 min | 345 | 0.54 | 2.59 | 0.673 | 65.0 |
| camp_M3_24h_hrrr_g0_ens | 3 | 81 min | seed 0: 345 (whole run 375, 393, 463) | 0.54 (seed 0 only) | 1.80 | 0.735 | 61.3 |

- The band change moved the one-seed result a little (381 to 345 km2 at 21 h, Jaccard 0.52 to 0.54): spot fires
  are random, and one cell of difference changes every later draw.
- Three seeds already lower the bits (2.59 to 1.80) and lift the AUC, because house probabilities are no longer
  0 or 1. Still worse than the fire's own base rate (0.99 bits).
- The A7 score is nearly all area (59.5 of 61.3). A8 replaces it with two ratios.
- Still wrong: slow in the first 9 h, too far south, no north-west lobe toward Chico, about 3,250 standing
  houses near Oroville modelled as lost.

### Road rule R1 on Camp (24 Nov 2026, FireSim 25b1403, one seed each, gust share 0; calibration)

63,237 thin road cells in the Camp box. Mapped area: 285 (incident) and 331 (satellite) km2 at 9.45 h, 376 at 21.45 h.

| run | L_cross | km2 at 3.35 h | km2 at 9.45 h | km2 at 21.45 h | Jaccard at 21.45 h | bits per building | AUC | A8 score (2.0 = no skill) |
|---|---|---|---|---|---|---|---|---|
| ..._g0_s1_v2 | rule off | | 153 | 345 | 0.54 | 2.59 | 0.673 | |
| ..._road0_s1 | 0 m | 56 | 208 | 442 | 0.51 | 2.29 | 0.705 | 3.55 |
| ..._road1_s1 | 1 m | 67 | 206 | 453 | 0.49 | 2.42 | 0.690 | 3.74 |
| ..._road2_s1 | 2 m | 74 | 210 | 444 | 0.48 | 2.46 | 0.687 | 3.82 |

- Roads were part of the slow start but not most of it: area at 9.45 h rises from 153 to about 208 km2, still
  well short of the mapped 285 to 331.
- The rule adds overrun in the south by 21 h (about 445 against 376 km2 mapped), so overlap falls a little.
- L_cross 0, 1 and 2 m are indistinguishable at one seed (seeds alone moved the area from 375 to 463 km2).
- Every A8 score is above 2.0: no skill yet against the fire's own rates. This is with uncalibrated priors.

### Search stage 1 and wind aloft for embers (24 Nov 2026; Camp, first 10 h, 2 seeds, road rule on unless said; calibration)

Scored at the satellite outline at 9.45 h (331 km2 mapped; incident outline 285 km2). A8 score 2.0 = no skill.
Area ratio below 1 means the burned-area forecast beats the mapped burned share of the box.

| setting (FireSim results/camp_2018/search1/) | km2 at 10 h (two seeds) | Jaccard at 9.45 h | area ratio | AUC | A8 score |
|---|---|---|---|---|---|
| g0_off_d150 (road rule off) | 159, 159 | 0.31, 0.30 | 1.28 | 0.577 | 4.79 |
| g0_road_d150 | 216, 219 | 0.30, 0.29 | 1.43 | 0.581 | 4.87 |
| g0_road_d400 (ember median 400 m) | 403, 420 | 0.35, 0.34 | 1.61 | 0.607 | 4.60 |
| g025_road_d150 (gust share 0.25) | 421, 394 | 0.33, 0.33 | 1.63 | 0.632 | 4.44 |
| g0_road_d150_E80 (embers on 80 m wind) | 308, 326 | 0.35, 0.37 | 1.40 | 0.609 | 4.49 |
| g0_road_d150_E850 (embers on 850 hPa wind) | 254, 289 | 0.49, 0.46 | 0.90 | 0.675 | 3.41 |

- Stage 1 as planned did not fit its time cap (2 of 12 settings); the rest above were run after a fix that made
  runs 3.3 times faster with identical output (the fields were being rebuilt on every ember lookup).
- More embers, further throws or more gust all burn more area but in the wrong place: overlap stays near 0.3.
- Transects of the model's inputs (no outcome data) showed the HRRR 10 m wind dying over Paradise and reversing
  west of it, while the 850 hPa wind holds 10 to 19 m/s toward Paradise and Chico. The 80 m wind follows the surface.
- With embers on the 850 hPa wind (A10, written before the run) the overlap at 9.45 h rises to 0.46 to 0.49 with
  less area burned, and the burned-area forecast beats its no-skill rate for the first time. Buildings are still
  about 2.5 times worse than the fire's own rate at 10 h (the record is not timed; A9).
- One fire, and the idea came from looking at it. A10's check stands: it must also help Tubbs or it is dropped.

### Camp stage 2 and the Tubbs cross-check of wind aloft (24 Nov 2026; gust share 0, road rule on, ember median 150 m; calibration)

| run (FireSim results/) | seeds | burned km2 | mapped km2 | overlap at last outline | area ratio | bits per building (own rate) | AUC | A8 score |
|---|---|---|---|---|---|---|---|---|
| camp_2018/..._g0_ens (road off, E0, earlier) | 3 | 375, 393, 463 | 376 | 0.54 (seed 0) | | 1.80 (0.99) | 0.735 | |
| camp_2018/..._road0_E850_ens3 | 3 | 525, 569, 568 (490 at 21.45 h, seed 0) | 376 | 0.61, 0.51, 0.57 | 0.92 | 1.64 (0.99) | 0.736 | 2.57 |
| tubbs_2017/tubbs_M3_44h_g0_road0_E0 | 2 | 238, 237 | 125 | 0.44, 0.44 | 1.50 | 1.62 (0.63) | 0.753 | 4.08 |
| tubbs_2017/tubbs_M3_44h_g0_road0_E850 | 2 | 268, 338 | 125 | 0.39, 0.32 | 1.91 | 2.87 (0.63) | 0.657 | 6.47 |

- Camp: embers on the 850 hPa wind hold up over 24 h and 3 seeds. Best Camp result so far, still short of no
  skill on buildings (1.64 against 0.99 bits) and overburning by 21 h (490 against 376 km2).
- Tubbs: the same change makes every score worse. By A10's rule E850 is dropped.
- Tubbs overruns with either wind (1.9 times the area, 2.2 times the houses with E0): the model reaches the
  south-west tip of the outline within about 11 h and then keeps spreading for 30 h with no suppression.
- House-to-house spread is 44 to 51 % of modelled house losses on Tubbs, about 32 % on Camp.
- First Tubbs runs were first tests of the whole chain on a second fire: the fire runs the right way (south-west
  to Santa Rosa's north edge) with nothing tuned to Tubbs.

### A11: embers lofted by intense fire (option EP), and the Tubbs first night (24 Nov 2026; calibration)

| run | seeds | burned km2 | overlap at last outline | area ratio | bits per building (own rate) | AUC | A8 score |
|---|---|---|---|---|---|---|---|
| tubbs E0 (rerun, identical) | 2 | 238, 237 | 0.44, 0.44 | 1.50 | 1.62 (0.63) | 0.753 | 4.08 |
| tubbs EP, I_loft 10 MW/m | 2 | 276, 319 | 0.39, 0.34 | 1.91 | 2.97 | 0.635 | 6.63 |
| tubbs EP, I_loft 30 MW/m | 2 | 390, 260 | 0.27, 0.40 | 1.93 | 2.95 | 0.643 | 6.61 |
| camp EP, I_loft 10 MW/m | 3 | 442, 480, 497 | 0.57, 0.50, 0.58 | 0.94 | 1.58 (0.99) | 0.752 | 2.53 |

- EP fails A11's rule: it makes Tubbs much worse than E0 at both I_loft values. It is dropped, with E850 and E80.
  Embers stay on the 20-ft wind. Camp's missed run west of Paradise is carried as a stated limit of the HRRR
  surface wind until wind comes from WindSim (candidate M4). Camp EP at 30 MW/m was not run (nothing to decide).
- Tubbs first night, E0, seed 0: 96 % of 594 satellite detections at 5.5 h lie on or within 190 m of modelled
  fire, with 128 km2 modelled burned at that time; 87 to 100 % at the four later passes. The mapped area at 43 h
  is 125 km2. So the model's first night covers the detections, and its 110 km2 of later growth (to 234 km2) is
  the overrun. The share measures misses only: it cannot show overrun.
- Tubbs houses, E0: 11,619 modelled destroyed against 5,185 recorded.

### A12: house-to-house spread scaled by wind (rule H1) (24 Nov 2026; embers on 20-ft wind, road rule on; calibration)

| run | seeds | burned km2 | overlap at last outline | houses modelled / recorded | bits per building (own rate) | AUC | A8 score |
|---|---|---|---|---|---|---|---|
| tubbs, H1 off | 2 | 238, 237 | 0.44, 0.44 | 11,619 / 5,185 | 1.62 (0.63) | 0.753 | 4.08 |
| tubbs, H1 on | 2 | 260, 242 | 0.40, 0.43 | 7,105 / 5,185 | 1.23 | 0.731 | 3.43 |
| camp, H1 off | 3 | 479, 513, 508 | 0.51, 0.51, 0.48 | 14,172 / 16,493 | 1.63 (0.99) | 0.753 | 2.81 |
| camp, H1 on | 3 | 461, 483, 512 | 0.50, 0.47, 0.47 | 12,002 / 16,493 | 2.03 | 0.709 | 3.27 |

- As predicted in A12: Tubbs improves (A8 4.08 to 3.43, modelled losses 2.2 to 1.4 times the record), Camp
  worsens (2.81 to 3.27, AUC 0.753 to 0.709), because the HRRR wind over Paradise is weak while the town burned.
  By A12's rule H1 is not kept.
- Five changes tested on 24 Nov. Kept: none yet as a fitted choice; the road rule is carried as an option
  (small gain in early spread). Dropped by their own rules: E80, E850, EP, H1. Each wind-dependent change helped
  one fire and hurt the other. The common cause is the wind input (HRRR 3 km surface wind over Paradise), not
  the rules themselves; they may be retested once the wind is better, under a new amendment.
- Standing with no fitted numbers (priors, road rule on, E0): Camp A8 2.81, AUC 0.753; Tubbs A8 4.08, AUC 0.753.
  Both worse than the no-skill 2.0. Nothing passes.

### A13: the HRRR wind against every station around each fire (24 Nov 2026; weather only, no fire outcome read)

FireSim `scripts/wind_check.py`, tables in FireSim `results/wind_check/` (commit 13502ca). Stations inside each
fire's box plus 0.75 degrees, hour by hour over the run window, HRRR analysis at the nearest lattice point.

| fire | stations | all: median HRRR / station speed | windy stations (observed mean 5 m/s or more) | their median speed ratio | their median gust ratio | ratio against height above HRRR terrain |
|---|---|---|---|---|---|---|
| Camp, 24 h | 46 (11 airport, 35 RAWS) | 1.46 | 13 | 0.79 | 0.93 | r = -0.03 |
| Tubbs, 44 h | 38 (12 airport, 26 RAWS; one dead anemometer left out) | 0.92 | 7 | 0.75 | 0.86 | r = -0.12 |

- Speed, by A13's rule: the windy-station median is under 0.85 on both fires, so the surface wind is multiplied
  by 1 / mean(0.79, 0.75) = 1.30 in fire runs from here on. HRRR's 10 m wind is about a quarter too slow where the
  wind was really strong: Jarbo Gap 9.8 m/s observed against 7.5, Saddleback 11.2 against 5.9, Pike County
  8.2 against 4.7, Chalk 5.8 against 1.5.
- Gusts, by the rule: 0.93 and 0.86 are inside 0.85 to 1.15 on both fires, so the HRRR gust is taken as sound and
  the gust share stays a number to fit (A7).
- Terrain, by the rule: no link between the miss and station height above the model's terrain, so no height
  correction is designed.
- What the rule does not capture, reported as seen: at sheltered stations HRRR is far too fast (Camp: 16 stations
  with a ratio above 2, all with observed means under 3.5 m/s), so one multiplier makes those worse. The analysis
  wind is too smooth: too slow on exposed ridges and gaps, too fast in sheltered canyons and forest. That is a
  terrain-and-roughness pattern, which is what the WindSim terrain run (A15) is for. Direction errors are 10 to
  30 degrees at windy stations and 50 to 170 at calm ones.
- Tubbs OVYC1 reported 0.0 m/s every hour and is left out; Camp ORRC1 has no wind readings.

### A14: the compressor on the Camp and Tubbs errors (24 Nov 2026; calibration fires; E0 runs, seed 0)

`python physics/fire_real.py Camp=<table> Tubbs=<table>`, result `results/physics/fire_real.json`; tables from
FireSim `results/error_tables/` (13502ca). 26 fire formulas in `physlib/terms.py` (list `FIRE`); 23 had inputs on
both fires (no weather-model terrain height in either table; house terms only in T3).

| table | readings (Camp, Tubbs) | each fire's level | spread before, after the winning formula | winning formula on the two fires pooled | bits saved per reading (largest of 19 shuffled nulls) | transfers both ways |
|---|---|---|---|---|---|---|
| T1 arrival, ln(observed / modelled) | 3,252, 1,360 | Camp -0.37, Tubbs +1.34 | 1.00, 0.41 | wind along the run, clock (bookkeeping), grass share, canopy cover, slope | 1.07 (0.07) | no |
| T2 reach (+1 model only, -1 record only) | 6,391, 2,802 | Camp +0.03, Tubbs +0.37 | 0.69, 0.50 | ln wind, wind aloft over surface, distance, shrub share, slope | 0.37 (0.06) | no |
| T3 houses, observed minus modelled share | 1,202, 962 blocks | Camp -0.02, Tubbs -0.26 | 0.41, 0.31 | contrast, timber share, canopy cover, night share, wind aloft | 0.34 (0.08) | one way only |

- **No finding under A14's rules.** No pooled formula transfers both ways: fitted on one fire, it codes the
  other worse than a plain offset (T1 and T2), or helps in one direction only (T3). And the noise-only twin failed
  on all three tables: on shuffled errors that keep their 3 km structure, the search still names two to five terms.
  So with two fires and errors this smooth in space, a named term is not yet evidence. The planted wind term was
  not recovered on T1 and the planted calm term not on T3; lee descent, embers and house gaps were recovered
  wherever they were planted.
- Levels (plain facts, not search results): on Camp the record shows fire at a point at 0.69 times the modelled
  time on average (the model is late, as the outlines said). On Tubbs the observed clock reads 3.8 times the
  modelled time, but that clock is an upper bound read on outlines from hour 35 on, so it overstates; Tubbs'
  overrun is the cleaner number: +0.37 on T2, and modelled house losses 26 points of share above the record.
- Leads, each from one fire or one table, driving nothing by themselves:
  1. Houses, both fires separately: `contrast` wins with a coefficient of -0.9 (Camp) and -0.6 (Tubbs), picked in
     30 of 30 bootstrap resamples. The model's block losses are too all-or-nothing: blocks it calls lost are lost
     less often, blocks it calls safe are lost more often. Part of this is the ensemble itself (2 or 3 seeds give
     shares of 0, 1/3, 2/3, 1). First step: at least 8 seeds, as A7 already asks, then see what contrast is left.
  2. Camp alone, arrival and reach: ln wind and wind-aloft-over-surface enter with nearly equal coefficients
     (3.7 and 3.5 in T1; 1.6 and 2.1 in T2), which together is a term in the 850 hPa wind: Camp's timing error
     follows the wind aloft, not the surface wind the model burned on. Spread on Camp falls from 1.00 to 0.28.
     This agrees with the transects and with A13 (surface analysis a quarter slow where the wind was strong). It
     does not hold on Tubbs.
  3. Tubbs alone, reach: overrun goes with calm hours (coefficient -2.8 on the calm share with the sign of fewer
     misses, more overrun in the long quiet tail) and lee ground; consistent with growth after the wind dropped,
     where the record has suppression and the model has none.
- Structure left after the winning formulas is large on all three tables (a point's leftover error is 54 to 70 %
  predictable from its neighbours in input space): the errors are smooth patches, not point noise.
- What this changes: the compressor cannot separate causes on two fires. The next calibration fires (Marshall,
  East Troublesome) matter more for it than more terms. Until then the levels and the two-fire tests of each
  change stay the deciding evidence.

### A13's speed scale in the fire runs, and A15's first station score (24 Nov 2026 evening; calibration)

Fire runs with the surface wind times 1.30 (A13's rule), otherwise the E0 runs (priors, road rule on, embers on
the 20-ft wind). FireSim results `camp_M3_24h_hrrr_g0_ws130_road0_E0_ens3`, `tubbs_M3_44h_g0_ws130_road0_E0`.

| run | seeds | burned km2 (mapped) | overlap at last outline | Camp at 3.35 h, model / mapped km2 | houses modelled / recorded | bits per building (own rate) | AUC | A8 score |
|---|---|---|---|---|---|---|---|---|
| camp, wind x1.00 | 3 | 479, 513, 508 (376) | 0.51, 0.51, 0.48 | 56 / 222 | 14,172 / 16,493 | 1.62 (0.99) | 0.753 | 2.81 |
| camp, wind x1.30 | 3 | 821, 805, 852 (376) | 0.42, 0.43, 0.40 | 182 / 222 | 17,888 / 16,493 | 1.56 (0.99) | 0.737 | 3.48 |
| tubbs, wind x1.00 | 2 | 238, 237 (125) | 0.44, 0.44 | | 11,619 / 5,185 | 1.62 (0.63) | 0.753 | 4.08 |
| tubbs, wind x1.30 | 2 | 296, 314 (125) | 0.36, 0.34 | | 15,730 / 5,185 | 2.55 (0.63) | 0.684 | 6.01 |

- The station-true wind level makes both fires score worse. It fixes what it should (Camp's first three hours:
  182 km2 modelled against 222 mapped, up from 56) and then feeds the error that was already the largest: fire
  that keeps running where the real ones stopped. Camp ends at 2.1 times the mapped area, Tubbs at 2.4 times.
- So the wind level was not the main fault. With the wind nearer the truth at exposed places, what is left is
  (a) the same multiplier also speeding up sheltered ground, where A13 showed the analysis is already 2 to 8
  times too fast, and (b) no end to spread: no suppression, no burnout, in the model by design (section 7).
- A13's rule stands as written (the scale is the station-based level); the numbers above are the standing with
  it. Nothing passes.

WindSim terrain wind W3 (A15), three bearings (30, 45, 60 degrees), each 2.30 million cells, worst
non-orthogonality 45, no divergence, no limiter; station table FireSim `results/wind_check/camp_2018_w3.txt`.

| class | station-hours (stations) | W3 RMSE, median ratio | W3 from 80 m over a clearing | HRRR 10 m |
|---|---|---|---|---|
| all | 28 (2) | 8.2 m/s, 2.09 | 6.4 m/s, 1.63 | 4.3 m/s, 0.92 |
| windward | 4 (1) | 7.6, 3.51 | 7.9, 3.60 | 1.5, 0.94 |
| lee | 24 (1) | 8.3, 1.70 | 6.1, 1.32 | 4.6, 0.87 |

- By A15's rule: only 2 stations lie inside the terrain runs (Jarbo Gap and Cohasset), so the check is too thin
  to decide and W3 is not used in any fire run.
- What the two stations show anyway: W3 is about twice too fast. Its level comes from the HRRR 80 m wind over
  the high ground upwind, carried down by a neutral log law; real air that night was stable and did not mix that
  momentum down everywhere. The prediction in A15 (good on ridges, wrong in the lee) was too kind: the level is
  wrong at both stations. The pattern (which ground is exposed, which sheltered) is untested, because two
  stations cannot test a pattern.


## A16 part 2: the overrun, searched with flank, backing, late-arrival and burn-duration terms (24 Nov 2026)

Run: `python physics/fire_real.py Camp=... Tubbs=... --a16` on the A14 tables (E0 runs, plain HRRR wind), terms and
table fixed in A16 and its note before the run. Output `results/physics/fire_real_a16.json`.

**No finding passes.** On both tables no formula transfers from one fire to the other, and the noise-only twin
names terms (5 on each table), so the search still over-reads these two fires. What follows are leads.

| table | readings | level (Camp, Tubbs) | pooled winner | bits saved per reading | best null | transfers |
|---|---|---|---|---|---|---|
| T2 reach | 9,193 | +0.03, +0.37 | wind_speed, wind_aloft, fuel_shrub, fuel_developed, flank_spread | 0.36 | 0.06 | no |
| T2o (points the model burned) | 7,519 | 0.34, 0.48 | wind_aloft, calm_share, night_share, fuel_shrub, burn_duration | 0.46 | 0.08 | no |

- The level itself is the main fact: 34 % of the ground the model burned on Camp and 48 % on Tubbs is outside
  the record.
- Late spread (predicted): the late group is named in every one of the 30 block-bootstrap draws on T2o, and its
  planted check passes. `burn_duration` is -0.019 per hour: ground the model reached in the last hours is about
  0.4 more likely to be overrun than ground it reached at the start of a 20-hour window. Tubbs alone names
  `late_arrival` (+0.84). This is the one overrun lead both fires share, and it says the modelled edge keeps
  running late in the window when the real one had slowed or was held.
- Flanks (predicted, not borne out): `flank_spread` is named pooled on T2 (bootstrap share 0.47, under the 0.5
  rule) with a negative sign, and on Tubbs alone with a positive one (+1.95). Camp alone names `backing_spread`
  with opposite signs on the two tables. No consistent flank or backing story.
- Camp alone: canopy cover on the line is the strongest single term (+3.5 on T2, +4.8 on T2o, 0.9 bits saved
  per reading). The Camp overrun sits in forest, which fits a fire that in the record was a wind-driven run
  through the towns and not a spread through timber on all sides.
- What it means for the model: a term that pays is a lead, not a correction. The lead to carry to Marshall and
  East Troublesome under its own amendment is a spread that weakens with hours since the wind event (night
  recovery, crews), and for Camp the timber and canopy spread rate under wind.

## A17: the free-burning window (25 Nov 2026)

Kyle's question: "can we test fires up until intervention? would that help?" Rule and score fixed in A17 before the
cut was computed. Numbers are from each run's `result.json` and the A14 tables; chart
`/mnt/project-files/wildfire/11_free_burning_window.png`.

The cut (end of the wind event at A13's windy stations): **Tubbs hour 13** (peak 14.7 m/s, under half from hour
13 on). **Camp: no cut inside the 24 hours** (peak 9.9 m/s, still 4.9 at hour 23). The prediction of 8 to 12 hours
was right for Tubbs and wrong for Camp.

| Camp, hours | mapped km² | model km², HRRR wind | overlap | model km², wind x1.30 | overlap |
|---|---|---|---|---|---|
| 3.35 | 222 | 56 | 0.10 | 182 | 0.25 |
| 9.45 | 331 | 208 | 0.30 | 379 | 0.36 |
| 21.45 | 376 | 442 | 0.51 | 778 | 0.42 |

| Tubbs, hours | model km² (HRRR wind) | share outside the final outline | detections on the modelled fire |
|---|---|---|---|
| 5.5 | 128 | 0.18 | 0.96 |
| 15.2 (first pass after the cut) | 171 | 0.31 | 0.87 |
| 43.0 | 234 (mapped 125) | 0.48 | |

- It helps, and it changes the reading of A13's wind scale. Up to 9.45 h the station-corrected wind is the better
  Camp run at both mapped times (overlap 0.10 to 0.25, and 0.30 to 0.36; area 0.82 and 1.15 of mapped against 0.25
  and 0.63). It only loses at 21 h, where the real fire grew 14 % in twelve hours and the model doubled.
- Tubbs at 5.5 h is already the size of the final fire with 18 % of it outside the final outline; every later
  hour adds mostly ground the real fire never took. No outline exists before hour 35, so there is no early overlap
  number for Tubbs, only this bound.
- Camp's slowdown is not the weather: the wind at the windy stations was still two thirds of its peak when the
  mapped fire all but stopped growing. That leaves crews, burnout and the ground it had reached (valley farmland,
  the lake, earlier burn scars) as the causes, none of which the model has. The weather cut cannot stand in for
  an intervention time on Camp; the incident status reports are the next source to open.
- Limits: three mapped times on Camp and none early on Tubbs; the 3.35 h Camp outline has a doubtful time stamp
  (noted in A5); houses cannot be scored by time. No gate changes.

## A16 part 1: the wide terrain wind and the contrast form W3c against stations (25 Nov 2026)

Three terrain-only WindSim runs (30, 45, 60 degrees; 144 km turned domain, 600 m cells, 2,073,600 cells each,
worst non-orthogonality 38, about 42 minutes each on 8 cores; residuals for p near 2e-3 at the end, so not fully
converged). Table: FireSim `results/wind_check/camp_2018_w3c_wide.txt` (`6d69a04`). 21 stations inside, 17 with
hours of 3 m/s or more, 158 station-hours in the 12 of 24 hours when the reference bearing was in range.

| | speed RMSE (m/s) | median ratio | bias | direction error |
|---|---|---|---|---|
| HRRR 10 m | 3.72 | 0.87 | -1.07 | 23° |
| W3c (HRRR level, terrain pattern) | 4.81 | 1.03 | +0.64 | 24° |
| W3 (terrain run's own level) | 3.89 | 1.15 | +0.48 | 58° |
| W3 over a clearing (decides nothing) | 3.23 | 1.08 | +0.44 | 58° |

Windward (13 stations): W3c 4.43, HRRR 3.19. Lee (5): W3c 5.81, HRRR 4.99.

**By A16's rule W3c does not earn a fire test, and by A15's rule neither does W3.** The prediction (W3c better at
sheltered stations) was wrong.
- W3c takes out HRRR's low bias (ratio 0.87 to 1.03) but adds scatter: at ridge stations it lifts an HRRR wind
  that was already about right (CDEC1 observed 3.9, HRRR 9.1, W3c 16.7; CBXC1 9.7, 9.1, 14.5; JBGC1 6.8, 7.7,
  12.3). At 600 m cells with a 3 km box the pattern is mostly "ridges faster", and HRRR's 3 km terrain already
  has the big ridges, so the speed-up is counted twice.
- With enough stations, W3's level is no longer twice too fast (1.15, against 2.09 on the two stations of the
  first check), but its direction is far worse than HRRR's (58° against 23°): one inflow bearing for a 144 km
  domain cannot follow the turning of the real flow.
- The clearing table has the lowest RMSE of all (3.23 against HRRR's 3.72, 13 % lower) but the same poor
  direction. It was fixed beforehand as deciding nothing, so it is a lead: the terrain run's 80 m wind brought
  down over open-ground roughness, with HRRR's direction kept, is the form to pre-register next, on Tubbs's
  stations as well as Camp's so that it is not tuned to one fire.
- Code fault found by the run: `box_mean` read the column spacing from distinct x values, which jitter by under
  a metre on a warped mesh; fixed in FireSim `2eef747` (nearest-neighbour spacing), tests pass.

## Correction, 25 Nov 2026 (A19): Camp's NASA FEDS outline times were read wrongly

FEDS outline times are half-day labels (night passes, afternoon passes), not clock times. The two Camp outlines
scored at 9.45 h and 21.45 h were really mapped at about 18.5 h and about 30 h. What this touches above:
- Every Camp A8 score, and A12's and A13's verdicts on Camp, compared the model at 21.45 h with a fire mapped
  about 8 hours later. The mapped area at the model's time was smaller than 376 km², so the Camp overrun is
  larger than stated everywhere above, and the x1.30 run's 778 km² is more than twice the real area, not twice.
- A17's Camp table: the rows at 3.35 h and 9.45 h against GeoMAC (222 and 285 km²) stand; the FEDS figures 331
  and 376 km² belong to about 18.5 h and 30 h. "The real fire grew 14 % in twelve hours" is still about right but
  for 18.5 h to 30 h. At 9.45 h the x1.30 run (379 km²) is 1.33 times GeoMAC's 285, not 1.15.
- A14, A16 and A18 tables: Camp's "record" in T2 and T2o is the outline of about 30 h, so Camp's overrun level
  (0.34 in T2o) is understated, and Camp's T1 arrival times at the FEDS outlines are about 9 hours early.
  Tubbs is not affected.
The Camp runs are being rescored with satellite pass times; the corrected numbers will be set beside the old ones
here, and the Camp error table rebuilt before the compressor reads Camp again.

## A18: the slow-edge stopping term on Camp and Tubbs (25 Nov 2026)

Run `fire_real.py --a16 --a18`, table T2o, output `results/physics/fire_real_a18.json`; chart
`/mnt/project-files/wildfire/12_overrun_by_speed_and_time.png`. Camp's table still carries the outline-time fault
of A19, so Camp's part is provisional until its table is rebuilt.

**No finding.** `slow_edge` is found when planted, and is named in the pooled winner (+0.24 for edges slower than
about 2.9 m/min), but it is chosen in only 13 % of bootstrap draws, does not transfer either way, and neither fire
alone names it. The prediction that it would take over from `burn_duration` was wrong: the late group is still
named in every draw.

Plain counts behind it (share of model-burned points the record does not show burned, by the model's own spread
rate there):

| m/min | under 1 | 1 to 2 | 2 to 5 | 5 to 10 | 10 to 20 | over 20 |
|---|---|---|---|---|---|---|
| Tubbs | 0.90 | 0.83 | 0.59 | 0.40 | 0.20 | 0.20 |
| Camp | 0.25 | 0.37 | 0.48 | 0.44 | 0.20 | 0.20 |

- Fast ground (over 10 m/min) is right four times in five on both fires: the wind-driven run is the part the
  model does well.
- On Tubbs, nearly everything the model burned slowly is ground the real fire never took. On Camp the slow ground
  is no worse than the middle. So "slow edges go out" would fix Tubbs and do little for Camp as tabled; it is a
  one-fire lead until Camp's table is corrected and Marshall and East Troublesome are in.
- By time both fires agree: the later the model reaches ground, the more likely the real fire never did (Tubbs
  from 23 % in the first sixth of the window to over 90 % after the first third; Camp from 18 % to 54 %).

## A19 Camp rescore and A18 Marshall: three fires now show the same fault (25 Nov 2026)

Runs on THE-COW (FireSim `18cc962` Camp, `8e137ea` and `77211e4` Marshall; E0 priors, 3 seeds unless said). Chart
`/mnt/project-files/wildfire/13_camp_marshall_area_over_time.png`. Old Camp `result.json` files are kept;
`result_a19.json` sits beside each.

Camp with corrected outline times (model km², 3-seed mean; x1.30 is seed 0 only):

| hours | mapped km² | E0, HRRR wind | ratio | overlap | E0, wind x1.30 | ratio |
|---|---|---|---|---|---|---|
| 3.35 (GeoMAC, doubtful time) | 222 | 76 | 0.34 | 0.10 | 182 | 0.82 |
| 6.95 (FEDS, was dropped) | 166 | 179 | 1.08 | 0.28 | 310 | 1.87 |
| 9.45 (GeoMAC) | 285 | 214 | 0.75 | 0.24 | 379 | 1.33 |
| 20.08 (FEDS) | 331 | 440 | 1.33 | 0.44 | 747 | 2.26 |

- Camp A8 at the corrected fit outline: E0 3.02 (was 2.81), x1.30 4.02 (was 3.48).
- **A17's reading of Camp is withdrawn in part.** "Early, the x1.30 wind is the better Camp run" rested on the
  3.35 h GeoMAC outline. The FEDS outline at 6.95 h is smaller than that outline (166 against 222 km²), which a
  growing fire cannot be, so the 3.35 h time stamp is wrong and that row is no longer used. At 6.95 h the plain
  HRRR run has the area right (1.08) and x1.30 is nearly twice too large. On Camp the wind scale does not help
  at any trustworthy time.

Marshall (ran unheld; ignition point from a landmark description, A18 note; outlines at 2.95 h and 15.27 h):

| hours | mapped km² | E0, HRRR wind | ratio | overlap | wind x1.30 | ratio | overlap |
|---|---|---|---|---|---|---|---|
| 2.95 | 19.9 | 13.5 | 0.68 | 0.46 | 18.7 | 0.94 | 0.41 |
| end (14 h) against 15.27 h | 25.3 | 59.5 | 2.35 | 0.27 | 78.8 | 3.1 | 0.21 |

- Both A18 predictions hold: x1.30 puts the area during the run inside 0.5 to 1.5 (0.94), and the model keeps
  growing after the wind eases (from 8.4 h to the end, +97 % and +92 %, against +27 % mapped over twelve hours).
- Overlap at 2.95 h (0.41 to 0.48) is at the published Marshall range (0.42 to 0.51) with no tuning, on area
  alone and one early outline; it is not a pass of anything.
- The model's growth speeds up between hours 8 and 11, when the observed wind is falling. That needs a look
  (wind turning the flank into unburned grass, or the HRRR wind not easing) before any stopping rule is written.
- HRRR wind at Marshall's 14 windy stations: median ratio 0.91, so A13's x1.30 is not supported there; foothill
  stations are 2 to 3 times over. A13's scale was set on two California fires and does not carry to Colorado.
- Houses (USGS CC0 points, stored, not scored under A18): 1,196 destroyed in the record; model 2,570 (E0) and
  4,209 (x1.30).

Across Camp, Tubbs and Marshall: while the wind drives the fire the modelled area is within about a third of the
mapped one; afterwards the model keeps growing (Camp 1.33 at 20 h, Tubbs about 1.9 at 43 h, Marshall 2.35 at
14 h) while the real fires all but stop, with 0 to 5 % official containment on Camp and Tubbs and none possible
on Marshall. The missing physics is what ends a run, and on Marshall crews cannot be the explanation.

## A18 East Troublesome: the model misses the run (25 Nov 2026)

Runs FireSim `f2a7f86` (E0) and `920d039` (x1.30), started from the 21 Oct 21:10 UTC outline (123.0 km²), 43 h,
3 seeds; chart `/mnt/project-files/wildfire/14_east_troublesome_area_over_time.png`.

| hours | mapped km² | E0 | ratio | overlap | x1.30 | ratio | overlap |
|---|---|---|---|---|---|---|---|
| 12.3 | 578 | 166 | 0.29 | 0.27 | 234 | 0.40 | 0.37 |
| 23.7 | 724 | 221 | 0.30 | 0.26 | 367 | 0.51 | 0.40 |
| 36.8 | 741 | 269 | 0.36 | 0.28 | 499 | 0.67 | 0.44 |

- A18's prediction (area ratio 0.5 to 1.5 during the run with x1.30) fails: 0.40 at 12.3 h. A8 3.49 and 3.69.
- The real fire took 455 km² in its first twelve hours, overnight, while the windy stations read 5 to 8 m/s. The
  model adds 43 km² (E0) or 109 km² (x1.30) in those hours and does its growing at hours 19 to 27, under the
  surface wind peak. The run was not in the 10 m wind the model is given.
- By A17's rule the wind does not ease until hour 40, so all three outlines are inside the free-burning window
  and there is no outline after it: this fire says nothing about stopping.
- Houses (stored, not scored): 618 destroyed in the record; model 74 (E0) and 596 (x1.30), with no skill in
  which ones (AUC 0.50 and 0.56).
- Candidates for what the model lacks, each a term to search before anything is changed: crown fire in
  beetle-killed lodgepole (LANDFIRE 2016 fuels predate much of the kill and carry no dead-canopy load), long
  spotting under the wind aloft, and the wind at ridge height. The model is the opposite of wrong here compared
  with the other three fires: in grass and oak under a wind event it runs right and then fails to stop; in
  timber it fails to run.

## A20: the search on four fires, leave one fire out (25 Nov 2026)

Outputs `results/physics/fire_real_a20_T2.json` and `fire_real_a20_T2o.json`. Tables: Camp (corrected, 6,145
points), Tubbs (2,802), Marshall (230), East Troublesome (7,400).

**No finding.** On both tables the pooled formula fails to beat the one-correction baseline on every one of the
four held-out fires (0 of 4; three were needed), and the noise-only twin again names terms (five on T2, four on
T2o).

| table | level per fire (Camp, Tubbs, Marshall, East Troublesome) | pooled winner | bits saved | best null |
|---|---|---|---|---|
| T2 reach | +0.07, +0.37, -0.37, -0.71 | wind_run, distance, fuel_timber, canopy_cover, slope_any | 0.29 | 0.05 |
| T2o | 0.41, 0.48, 0.11, 0.34 | wind_speed, wind_aloft, canopy_cover, humidity, burn_duration | 0.30 | 0.04 |

- The levels carry most of what is known: Tubbs overruns, East Troublesome misses (71 % of its reach points are
  ground only the real fire took), and Camp's corrected overrun share is 0.41 (it was 0.34 on the wrong times).
  Marshall's low 0.11 on T2o is against its final outline at 15 h, inside which most of the model's early burn
  lies; its overrun is in area, later.
- Leads that survive resampling (block-bootstrap share): on T2o the late group 1.0 (third search running),
  moisture 0.93 (humid hours go with overrun: the model burns on through the night recovery), canopy cover 0.83;
  on T2 distance 1.0, canopy cover 0.93 (canopy on the line goes with overrun, +3.1), fuel 0.77 (timber on the
  line goes with misses, -1.5). The canopy and timber signs pull opposite ways, which is the Camp and East
  Troublesome contrast in one line: the model burns too far through sheltered canopy at a creep and not far
  enough through timber that crowned.
- `slow_edge` and the flank terms are not in either winner.
- What the search itself shows: with four fires the unit of evidence is the fire, and four is still too few for
  a formula to carry from three to the fourth; and a noise twin that names terms on every table since A14 means
  the term cost is too low for errors this patchy. That is a fault in how the search is set for fire, to be
  fixed (a cost raised until the twin is silent, set on the twin alone) before the next reading, under its own
  amendment.

## A21 and A22 (term): a search that is silent on noise, and the held-edge term (25 Nov 2026)

Outputs `results/physics/fire_real_a21.json` and `fire_real_a22.json`.

A21, thinning chosen on noise alone (five noise-only twins per step; count that named any term, T2 / T2o):
300 m 5 / 5, 600 m 5 / 4, 900 m 4 / 3, **1.5 km 0 / 0**. From here the fire search runs on the 1.5 km lattice
(659 reach points and 351 model-burned points over four fires). The prediction (step 5 or 10) held. At this
setting the noise twin passes for the first time since A14, and every planted term but the flank term on T2o is
still found.

The real search at that setting: **still no finding** (T2: 0 of 4 folds transfer; T2o: 1 of 4, Marshall, which
has 5 points). What is left standing after the noise is taken out, by block-bootstrap share:
- T2: distance 0.97, canopy cover 0.83 (+3.6: canopy on the line goes with overrun), fuel 0.60 (timber -1.6:
  goes with misses).
- T2o: canopy cover 0.93 (+4.9), fuel 0.77 (timber -2.4), moisture 0.70 (humid hours with overrun), late 0.57.
- Gone at this setting: the wind terms, flank, slow_edge. Those were patch fits.

A22's term `held_edge(L)` (model flame length at arrival under 1.22 or 2.44 m): found when planted, **not named**
on the real errors (the prediction was wrong). The plain counts say why (share of model-burned points outside
the record, by the model's flame length there):

| | under 1.22 m | 1.22 to 2.44 m | over 2.44 m |
|---|---|---|---|
| Tubbs | 0.62 | 0.56 | 0.31 |
| Camp | 0.26 | 0.28 | 0.52 |
| East Troublesome | 0.25 | 0.56 | 0.41 |
| Marshall (130 points) | 0.12 | 0.00 | 0.11 |

Tubbs's overrun is weak edge, as a held-edge rule assumes. Camp's is the opposite: its wrong ground is where the
model has tall flames, which with the canopy lead means the model drives a strong fire through forest the real
fire did not take. One stopping rule will not serve both. The H2 model runs (A22) are in progress and will be
read by their fixed rule; this term result says to expect a gain on Tubbs and none on Camp.

## A23 (term): the dry-crown term (25 Nov 2026)

Output `results/physics/fire_real_a23.json` (T2, 1.5 km lattice, four fires, tables `*_E0_a23.npz`).

`dry_crown(m)` (a cell whose model surface intensity would start a crown fire at foliar moisture m, 10 to 100 %,
but does not at the model's fixed 100 %): found when planted, **not named** on the real errors. The winner is
unchanged from A21 (wind run, distance, timber -1.6, canopy cover +3.6) and 0 of 4 folds transfer. The
prediction (named, with a negative sign, on East Troublesome) was wrong.

The plain counts say why. Share of reach points the model missed on East Troublesome, by crown class:

| no canopy | crowns at 100 % | crowns only if drier | never crowns |
|---|---|---|---|
| 0.65 | 0.80 | 0.80 | 0.83 |

The miss is about 0.8 in every class, cells the model already crowns included. So the timber miss is not a
crown-initiation threshold, and lowering foliar moisture in the model would not close it. By A23's own wording,
the next terms are the wind aloft over the fire and spotting distance. On Camp the cells that crown at 100 %
are overrun 0.48 of the time (missed 0.13), the same picture as the flame-length table above: the model's
strong fire in forest goes too far there.

## A22 (model runs): the held-edge rule H2 is not kept (26 Nov 2026)

Runs in FireSim `results/*/..._E0_H2_122*` and `..._E0_H2_244*` (M3, E0 priors, HRRR as analysed, 3 seeds, Tubbs 2).

| | E0 | H2(1.22 m) | H2(2.44 m) |
|---|---|---|---|
| Area ratio at last mapped time: Camp (20.08 h) | 1.33 | 0.54 | 0.00 |
| Tubbs (42.98 h) | 1.86 | 1.03 | 0.69 |
| Marshall (end state) | 2.35 | 1.35 | 0.56 |
| East Troublesome (36.83 h) | 0.36 | 0.20 | 0.18 |
| First mapped time: Camp overlap (3.35 h) | 0.106 | 0.011 | 0 |
| Marshall overlap (2.95 h) | 0.461 | 0.385 | 0.375 |
| Tubbs outside-share (5.5 h) | 0.18 | 0.13 / 0.16 | 0.18 / 0.15 |
| A8: Camp | 3.02 | 4.35 | 5.92 |
| Tubbs | 4.08 | 2.75 | 2.79 |
| Marshall | 2.45 | 1.94 | 2.07 |
| East Troublesome | 3.49 | 3.66 | 3.53 |

By the rule fixed in A22, **neither setting is kept**.
- H2(1.22) fails three ways: Camp's ratio moves away from 1 (1.33 to 0.54), the first-time overlap drops by more
  than 0.02 on Marshall (0.076) and Camp (0.095), and Camp's A8 is worse by 1.33.
- H2(2.44) never lets Camp start: the head-fire flame at the ignition point is under 2.44 m in the first hour
  and the rule is on from minute 0, so all three seeds stay at one 30 m cell. Under 1.22 one Camp seed goes out
  at ignition and two escape by embers (263 and 333 km²).
- The prediction was wrong in size: H2(1.22) trimmed Tubbs and Marshall more than predicted (1.03 and 1.35, not
  above 1.4), and both settings cut Camp hard instead of doing little.

What it does show: on Tubbs, H2(1.22) lands the area at 123, 125 and 129 km² against 108, 122 and 125 mapped,
with overlap up at every outline and modelled houses destroyed 5,674 against 5,185 observed (E0: 11,619). On
Marshall the end state improves (overlap 0.27 to 0.33) but the first three hours get worse, when the real fire
was a wind-driven grass run that nobody held. This agrees with the term result above: Tubbs's overrun is weak
edge late in the fire; Camp's and Marshall's early runs are not. A rule that holds weak edges from the first
minute is the wrong shape. The lead for a new amendment is a rule that is off while the fire is in its
wind-driven run and comes on only afterwards (and never at the ignition), with "afterwards" defined from
forecast-available weather, not from the fire record.

## A25 part 1 (term): the Cruz crown fire rate (26 Nov 2026)

Output `results/physics/fire_real_a25.json` (T2 and T2o, 1.5 km lattice, four fires, A23 tables).

`cruz_crown` and `cruz_active` (Cruz, Alexander and Wakimoto 2005): found when planted on both tables, **not
named** on the real errors (block-bootstrap share 0.03 on T2, 0 on T2o). T2's winner is unchanged (wind run,
distance, timber -1.6, canopy cover +3.6; 0 of 4 folds transfer); T2o's is canopy cover alone (+1.4, share 0.93),
with fuel 0.70, moisture 0.67 and late arrival 0.53 behind it. The noise twin is silent on both.

The prediction was half right: not named on T2, as expected, because with window-mean wind and moisture East
Troublesome has the lowest Cruz rate of the four (21 m/min) and so the term cannot carry its miss. It was not
named on T2o through Camp either. What this says: a crown-rate formula fed the window-mean weather does not sort
the errors, so the test of the formula is the model run, where it sees each hour's wind and moisture (East
Troublesome's first 12 hours had 1-h moisture 3.9 to 6 %, where the Cruz rate in a timber cell at 5 m/s wind and
CBD 0.08 is 43 m/min against the model's 4 m/min). That run, setting C1, was fixed in A25 part 2 before this
result and is queued on THE-COW after InSAR and wind.

## A24 (term and model runs): the held edge after the wind event, H3 (26 Nov 2026)

Term (tables `*_E0_a24.npz`, which also carry `u700` and `u10_marr`): `held_after_event(L)` found when planted,
noise twin silent, **not named** on T2o (winner: timber, canopy cover, humidity, burn duration). The plain count
is sharper: on Tubbs, ground the model reaches after the wind event ends is wrong ground 94 to 100 % of the time
(22 points) against 34 % before the cut, whatever the flame length; on East Troublesome it is mostly right ground.

Model runs (E0 priors, HRRR as analysed, 3 seeds, Tubbs 2; East Troublesome H3(2.44) still to run):

| | E0 | H2(1.22) | H3(1.22) | H3(2.44) |
|---|---|---|---|---|
| Marshall overlap at 2.95 h | 0.461 | 0.385 | 0.461 | 0.461 |
| Marshall area ratio, end | 2.35 | 1.35 | 1.62 | 0.96 |
| Marshall overlap, end | 0.27 | 0.33 | 0.35 | 0.49 |
| Marshall A8 | 2.45 | 1.94 | 1.94 | 1.88 |
| Tubbs ratio at 42.98 h | 1.86 | 1.03 | 1.50 | 1.40 |
| Tubbs overlap at 42.98 h | 0.44 | 0.47 | 0.52 | 0.55 |
| Tubbs 5.5 h outside-share | 0.18 | 0.13 / 0.16 | 0.18 / 0.16 | 0.18 / 0.16 |
| Tubbs A8 | 4.08 | 2.75 | 3.39 | 3.28 |
| East Troublesome ratio at 36.8 h / A8 | 0.36 / 3.49 | 0.20 / 3.66 | 0.34 / 3.51 | to run |

By A24's fixed rule H3 is **not kept**: Camp's HRRR wind never falls to half its peak inside its window, so H3 is
E0 there and Camp's ratio cannot move toward 1, as A24 said before the runs. On the other two it passes every
other clause (Marshall and Tubbs ratios move toward 1, first-time overlap unchanged, A8 better on both).
Predictions: Tubbs right (1.4 to 1.7), Marshall right at 2.44 (0.96) and over at 1.22 (1.62 against 1.0 to 1.5).

What it shows: H3(2.44) is the best Marshall run so far on every score (end ratio 0.96, overlap 0.49, houses
1,750 against 1,196 observed with AUC 0.85), and it keeps the early grass run whole. Tubbs's overlap is the best
yet at every outline, but the model has 176 km² burned by the cut at hour 17, above every mapped outline, so most
of Tubbs's overrun is in the wind run itself and no stopping rule after it can remove it. Camp's overrun is the
same kind. The open fault on the overrun fires is now during the run (Camp, Tubbs), and on East Troublesome it is
the run that does not happen; A25's crown rate (C1, queued) is the next test of the second, and it will likely
make the first worse, which A25 already says.

A24 completed (27 Nov 2026). East Troublesome H3(2.44): ratio 0.29 / 0.30 / 0.34 at 12.3 / 23.7 / 36.8 h, overlap
0.272 / 0.256 / 0.266, A8 3.51 (1.82 + 1.69), houses 68 of 618 (AUC 0.50); identical to H3(1.22) to the tenth of a
km² until hour 28, then flat at 251 km². The reading above stands. The plain counts behind the term result:

| share of model-burned points the record does not show burned | before the cut | after, flame < 1.22 m | after, 1.22 to 2.44 m | after, > 2.44 m |
|---|---|---|---|---|
| Tubbs | 0.34 (74) | 0.94 (17) | 1.00 (4) | 1.00 (1) |
| East Troublesome | 0.38 (53) | 0.17 (6) | 0.00 (2) | 0.00 (1) |
| Camp / Marshall | 0.42 (188) / 0.00 (5) | none | none | none |

Before each cut every H3 run is identical to E0 (Marshall and East Troublesome hour by hour, Tubbs seed 0), so the
rule changes nothing it should not.

## A25 part 2 (model runs): the Cruz crown rate, setting C1 (28 Nov 2026)

Runs (FireSim fd54baa, 1dae85c, 219c0df, 4195173): E0 priors, HRRR as analysed, 3 seeds (Tubbs 2). East
Troublesome finished seed 0 only inside the 115-minute cap (A25 note 2), so its row is one seed, at all three
outlines.

| | E0 | C1 |
|---|---|---|
| East Troublesome ratio / overlap at 12.3 h | 0.29 / 0.272 | 1.19 / 0.411 |
| at 23.7 h | 0.30 / 0.256 | 1.47 / 0.395 |
| at 36.8 h | 0.36 / 0.277 | 1.70 / 0.401 |
| East Troublesome A8 / houses (618 observed) | 3.49 / 74 | 12.67 / 4,127 |
| Camp ratio at 20.08 h / A8 | 1.33 / 3.02 | 5.19 / 9.06 |
| Tubbs ratio at 42.98 h / A8 | 1.86 / 4.08 | 7.49 / 13.93 |
| Marshall ratio at end / A8 | 2.35 / 2.45 | 2.43 / 2.58 |

By A25's fixed rule C1 is **not kept**: East Troublesome's ratio moves toward 1 at 12.3 h and 23.7 h but away at
36.8 h (0.64 off to 0.70 off) and its A8 is far worse; Camp and Tubbs are far worse on every clause. Predictions:
East Troublesome's 12.3 h ratio was predicted 0.4 to 0.7 and came out 1.19 (too low a guess); Camp overrunning
more was right.

What it shows: the timber fire now runs. At 12.3 h C1 has the best East Troublesome shape yet (overlap 0.41
against 0.27), so the miss there was the crown rate, as A23's class table pointed to. But the same rate in every
canopy cell is far too strong elsewhere and later: 99.5 % of torching cell-hours were outside Cruz's fitted range
(1-h moisture under 7 %, canopy bulk density under 0.12, wind over 32 km/h), Tubbs's oak woodland is not the
conifer stands the formula was fitted on, and embers rose 40 to 60 times on East Troublesome and about 3 times on
Tubbs, which drives the house counts. Leads for a new amendment, compressor first: the crown rate only where the
stand is conifer (LANDFIRE existing vegetation type), held to the fitted range at its edges; and the ember source
tied to the crown fraction rather than to intensity alone.

## A26 (model runs): conifer-only Cruz rate held to its fitted range (C2), with and without H3(2.44) (28 Nov 2026)

Runs FireSim 97b9969 to eba9990 (E0 priors, HRRR as analysed, 3 seeds, Tubbs 2; East Troublesome C2 scored on the
two seeds that finished inside the cap). Term step: `cruz_conifer_held` found when planted, not named (as
predicted).

| | E0 | C2 | C2+H3(2.44) |
|---|---|---|---|
| East Troublesome ratio 12.3 / 23.7 / 36.8 h | 0.29 / 0.30 / 0.36 | 0.53 / 0.83 / 1.04 | 0.53 / 0.83 / 0.97 |
| East Troublesome overlap at 12.3 h / A8 / houses (618) | 0.272 / 3.49 / 74 | 0.441 / 3.03 / 664 | 0.441 / 3.10 / 671 |
| Tubbs ratio at 42.98 h / overlap / A8 | 1.86 / 0.44 / 4.08 | 2.44 / 0.34 / 4.84 | 1.71 / 0.47 / 3.60 |
| Marshall overlap at 2.95 h / end ratio / A8 | 0.461 / 2.35 / 2.45 | 0.406 / 0.88 / 2.39 | 0.406 / 0.88 / 1.95 |
| Camp ratio at 20.08 h / A8 (C2 = C2+H3 on Camp) | 1.33 / 3.02 | 3.17 / 5.65 | same |

By A26's fixed rule C2+H3 is **not kept**, for two reasons: Camp's last ratio moves away from 1 (1.33 to 3.17)
and its A8 is worse by 2.6; and Marshall's overlap at its first mapped time drops by 0.055, over the 0.02 allowed
(C2 changes Marshall's first three hours slightly through its few conifer cells). C2 alone fails A25's rule on
Camp and Tubbs. Predictions: East Troublesome (0.5 to 0.9 at 12.3 h), Camp (2 to 4) and Marshall right; Tubbs
wrong (3 to 6 predicted, 1.71 came out).

What it shows: the timber miss is solved in kind. East Troublesome runs at the right pace and size for the first
time (1.04 at 36.8 h, houses 664 against 618, house AUC 0.50 to 0.72), with spotting 20 times E0 against C1's 40
to 60. Tubbs and Marshall are their best yet with the after-wind hold. Camp is now the one fire that fails: its
1-h moisture is under Cruz's 7 % floor in every torching cell, so the held rate is the formula's edge everywhere,
and its spotting is 2.3 times E0. The next lead (coordinator's, written in A26): the ember source tied to the
crown fraction rather than to fireline intensity, compressor first, under its own amendment.

## A27 (model runs): embers counted by the fuel a cell burns (E1), on C2+H3(2.44) (28 Nov 2026)

Runs FireSim 676a12f (E0 priors, HRRR as analysed, 3 seeds, Tubbs 2; Camp C2+E1, no wind-event cut; outputs
e6068ef, 0c5363c, 32fec61, 6c10b54). Compressor step on the A26 tables (`_a27`, 792b639): planted checks pass on
T2 and T2o; `ember_rate_excess` is **named on T2** (reach) with b = +0.17 at L about 240 m, as signed, but is chosen
in only 53 % of bootstraps and does not transfer (leave one out fails on three of four fires). It is **not named on
T2o**, where it was predicted to be; the T2o winner is fuel, canopy cover, dead moisture (b = +13, not told from
humidity) and late arrival, none transferring. So the term is a weak lead, not a finding.

| | E0 | C2+H3 (A26) | C2+H3+E1 |
|---|---|---|---|
| East Troublesome ratio 12.3 / 23.7 / 36.8 h | 0.29 / 0.30 / 0.36 | 0.53 / 0.83 / 0.97 | 0.30 / 0.34 / 0.38 |
| East Troublesome overlap 12.3 h / A8 / houses (618) | 0.272 / 3.49 / 74 | 0.441 / 3.10 / 671 | 0.278 / 3.38 / 129 |
| Tubbs ratio at 42.98 h / overlap / A8 | 1.86 / 0.44 / 4.08 | 1.71 / 0.47 / 3.60 | 1.46 / 0.50 / 3.02 |
| Tubbs 5.5 h outside-share (seeds) | 0.18 | 0.186 / 0.179 | 0.084 / 0.169 |
| Marshall overlap 2.95 h / end ratio / A8 / houses (1,196) | 0.461 / 2.35 / 2.45 / 2,570 | 0.406 / 0.88 / 1.95 / 1,645 | 0.446 / 1.03 / 2.09 / 2,048 |
| Camp ratio 20.08 h / overlap / A8 / houses (16,493) | 1.33 / . / 3.02 / 14,172 | 3.17 / . / 5.65 / 18,101 | 1.92 / 0.134 / 3.82 / 16,376 |
| Spot fires, late hour (ET h43 / Camp h24) | 1,350 / 34,700 | 28,100 / 79,500 | 670 / 27,300 |

(The A26 C2+H3 figures are those this file gave for A26; the run session's rescore gives East Troublesome 0.95 / 1.08
and Marshall 0.96 for the same runs, which changes no verdict.)

By A27's fixed rule C2+H3+E1 is **not kept**, on Camp alone: its last ratio moves from 1.33 to 1.92 (away from 1 by
0.59, over the 0.1 allowed) and its A8 is worse by 0.80. Every other clause passes: East Troublesome moves toward 1
at every time (barely, 0.36 to 0.38), first-time overlaps are within 0.02 (Marshall 0.446 against 0.461, Tubbs's
outside-share lower), and A8 improves on East Troublesome, Tubbs and Marshall. Predictions: Camp 1.8 to 2.8 right;
Camp and East Troublesome spot fires 0.5 to 1.5 times E0 right (0.79, 0.50); Tubbs 1.5 to 1.7 slightly wrong (1.46);
Marshall's first-time overlap wrong (0.446, not 0.415: E1 did touch Marshall's early hours); East Troublesome 0.8 to
1.05 at 36.8 h **wrong** (0.38).

What it shows: E1 is right where crown embers were inflated (Camp's overrun halves, Marshall and Tubbs reach their
best sizes and A8 yet, house counts on Marshall and Camp close in on observed), but it takes away all of C2's gain on
East Troublesome. That gain came from rate-inflated spotting, not the crown rate itself: with embers counted by fuel,
the timber fire again runs at E0's pace. So the two fires pull the ember count in opposite directions: Camp (dry
conifer and shrub, 1-h moisture under 7 % everywhere) still overruns on the C2 rate, and East Troublesome needs long
crown spotting that the fuel-burned count does not give it (its runs in the real fire were wind-driven crown runs with
spotting kilometres ahead). Leads for a new amendment, compressor first: (1) on Camp, the dead-moisture term T2o named
here (too far where it is driest) alongside the C2 rate held at its 7 % floor; (2) on East Troublesome, throw distance
for crown embers lofted by the plume (Albini-style lofting height from crown flame length) rather than more embers.

## A28 (model runs): embers counted by fuel mass consumed, no rate in the count (E2), on C2+H3(2.44) (28 Nov 2026)

Runs FireSim 8770ece and on (E0 priors, HRRR as analysed, 3 seeds, Tubbs 2; Camp C2+E2, no wind-event cut; outputs
143ade0, 174c613, 5b29f9d, 97bf9ce). R_ref by A28's rule, fixed before any E2 run: 10.552 m/min (per-fire medians Camp
3.51, Tubbs 4.08, Marshall 21.90, East Troublesome 4.22). Because Marshall's fast grass pulls the equal-weight pooled
median far above the other three fires' own, E2 gives a median surface cell about 2.5 to 3 times its E0 count on Camp,
Tubbs and East Troublesome and about 0.5 times on Marshall. Compressor step (tables from the A27 runs, 0f54de0):
`ember_mass_gap` **not named** on T2o or T2 (planted checks pass, noise twin names nothing). On T2 the best model holding
it is 16.6 bits behind the winner, with b = +0.33, the opposite sign to the b < 0 predicted. Prediction wrong.

| | E0 | A27 (E1) | A28 (E2) |
|---|---|---|---|
| Marshall ratio 2.95 / 15.27 h | 0.68 / 2.35 | 0.74 / 1.03 | 0.59 / 0.89 |
| Marshall first-time overlap / A8 / houses (1,196) / AUC | 0.461 / 2.45 / 2,570 / 0.837 | 0.446 / 2.09 / 2,048 / 0.819 | 0.419 / 1.77 / 1,195 / 0.834 |
| Tubbs ratio 42.98 h / overlap / 5.5 h outside-share | 1.86 / 0.437 / 0.18 | 1.46 / 0.498 / 0.084, 0.169 | 1.53 / 0.504 / 0.135, 0.151 |
| Tubbs A8 / houses (5,185) | 4.13 / 11,619 | 3.02 / 6,207 | 3.22 / 8,314 |
| Camp ratio 20.08 h / first overlap / A8 / houses (16,493) | 1.33 / 0.106 / 3.02 / 14,172 | 1.92 / 0.134 / 3.82 / 16,376 | 2.52 / 0.136 / 4.79 / 17,263 |
| East Troublesome ratio 12.3 / 23.7 / 36.8 h | 0.29 / 0.30 / 0.36 | 0.30 / 0.34 / 0.38 | 0.32 / 0.38 / 0.44 |
| East Troublesome A8 / houses (618) / AUC | 3.49 / 74 / 0.50 | 3.38 / 129 / 0.54 | 3.11 / 152 / 0.56 |
| Spot fires, late hour (Marshall h14 seed mean / Camp h24 / ET h43) | 1,300 / 34,700 / 1,350 | 780 / 27,300 / 670 | 410 / 39,800 / 2,140 |

By A28's fixed rule C2+H3+E2 is **not kept**, on three clauses: Camp's last ratio moves away from 1 (1.33 to 2.52), Camp's
A8 is worse by 1.77, and Marshall's first-time overlap falls by 0.042 (over the 0.02 allowed). East Troublesome moves
toward 1 at every time and A8 improves on Marshall, Tubbs and East Troublesome. Predictions: Camp 1.5 to 1.9 wrong (2.52:
E2 raised Camp's embers, because R_ref sits three times above Camp's own surface rate, which A28 did not foresee);
East Troublesome 0.5 to 0.9 wrong (0.44; spot fires 2.3 to 4.7 times A27 against 3 to 10 predicted); Tubbs 1.3 to 1.6
right; Marshall 0.7 to 1.0 right, with the house risk predicted not seen (1,195 houses against 1,196 observed, its
best house count yet).

What A26 to A28 show together: the ember count moves Camp and East Troublesome together, both up or both down, so no
choice of ember source fixes both. East Troublesome gains only about 0.06 for each doubling of its spot fires, while
Camp gains about 0.6. Camp's overrun is the C2 rate in its dry fuel (1-h moisture under Cruz's 7 % floor everywhere),
not its embers. East Troublesome's remaining miss is not ember numbers either: with C2's rate and no ember inflation
it stays near 0.4, so the run it misses is spread, not spotting count. Leads, each under its own amendment, compressor
first: (1) Camp: ~~where C2 is used outside its moisture range, return to the R91 rate~~ (struck the same day: the runs' cruz_range files show 1-h moisture under 7 % in 95 to 100 % of torching cell-hours on all four fires, so that limit would undo C2 everywhere, not only on Camp; the single-fire searches on the A27 tables name canopy cover alone on Camp's T2o, so Camp's overrun sits in its canopy cells under C2);
(2) East Troublesome: the overnight run (hours 12 to 27) under the wind aloft and the dry, warm night, which the T2
search has named as wind every time (`wind_speed` +0.40 here); (3) keep E1 as the ember source for both, the only
setting that moved every fire's house count toward observed.

## A29 (compressor only): what separates Camp's overrun from East Troublesome's miss (28 Nov 2026)

Tables FireSim d11cab4 from the four A27 runs (C2+H3+E1; Camp C2+E1); search gzfire 47ce901. Night is the sun below
-0.833 degrees at the hour's midpoint (NOAA GML solar position equations, checked against Paradise on 8 Nov 2018).
Planted checks pass for all three new terms (cbd_lift on T2 with wind beside it); the noise twin names nothing. Marshall
has too few thinned points (7 and 11) for a fire-alone search. Signs: T2's y is model-burned minus observed-burned
(+ is overrun), T2o's y is 1 where the model burned and the record did not; each fire's own mean is removed first.

| Search | Named (coefficient) | Bits saved per reading |
|---|---|---|
| Camp alone, T2o | canopy cover (+2.65) | 0.55 |
| Camp alone, T2 | wind speed (+1.94), wind aloft (+1.93), canopy cover (+2.11), night_aloft (-0.45) | 0.66 |
| East Troublesome alone, T2o | wind run (-0.22), ember at 3 km (-1.67) | 0.26 |
| East Troublesome alone, T2 | wind speed (+1.01), wind aloft (+0.48), distance (-0.23), shrub (+2.08), c2_canopy (+1.12) | 0.68 |
| Tubbs alone | T2 calm share (-3.64); T2o nothing | 0.23 |
| Pooled T2 | wind speed, distance (-0.26), canopy cover (+1.27), c2_canopy (+0.64, bootstrap 0.43), night_aloft (-0.20, 0.23) | 0.30, no transfer |
| Pooled T2o | wind run, timber (-1.21), canopy cover (+2.89); new groups bootstrap 0.00 / 0.00 / 0.10 | 0.18, no transfer |

Predictions: Camp naming c2_canopy, wrong (plain canopy cover is named; cbd_lift not, right); East Troublesome naming
night_aloft and not c2_canopy, wrong on both; nothing transferring, right. No finding.

What it shows, read as leads: (1) the C2 crown rate overruns under closed canopy on **both** Camp and East Troublesome
(East Troublesome's c2_canopy is +, and pooled c2_canopy is + in 43 % of bootstraps), so C2 is not what East
Troublesome needed; A27 already showed its gain came from embers. (2) East Troublesome's misses lie far from the
ignition (distance -) and outside the C2 canopy cells, with ember reach at 3 km on T2o: the far reach of the 21 October
run is missing, not the near crown run. (3) Night wind aloft goes with misses on Camp, not East Troublesome. So the next
model test drops C2 and keeps the two pieces that helped everywhere (H3(2.44) and E1) on the R91 crown rate (A30).

## A30 (model runs): R91 crown rate with H3(2.44) and E1, no C2 (28 Nov 2026)

Runs (E0 priors, HRRR as analysed, 3 seeds, Tubbs 2; Camp R91+E1, no wind-event cut; outputs 7b1ca08, f502e80, 081659f,
441d724).

| | E0 | A24 H3(2.44) | A30 |
|---|---|---|---|
| Marshall ratio 2.95 / 15.27 h | 0.68 / 2.35 | 0.68 / 0.96 | 0.74 / 1.00 |
| Marshall first-time overlap / A8 / houses (1,196) / AUC | 0.461 / 2.45 / 2,570 / 0.837 | 0.461 / 1.88 / 1,750 / 0.849 | 0.423 / 1.95 / 1,455 / 0.806 |
| Tubbs ratio 35.25 / 40.9 / 42.98 h | 1.98 / 1.85 / 1.86 | 1.63 / 1.44 / 1.40 | 1.26 / 1.11 / 1.09 |
| Tubbs overlap at 42.98 h / 5.5 h outside-share / A8 | 0.437 / 0.18 / 4.13 | 0.547 / 0.180, 0.163 / 3.28 | 0.555 / 0.084, 0.080 / 2.81 |
| Tubbs houses (5,185) / AUC | 11,619 / 0.753 | 10,602 / 0.771 | 4,694 / 0.650 |
| Camp ratio 3.35 / 6.95 / 9.45 / 20.08 h | 0.34 / 1.08 / 0.75 / 1.33 | (no cut: E0) | 0.07 / 0.65 / 0.50 / 1.13 |
| Camp first overlap / A8 / houses (16,493) / AUC | 0.106 / 3.02 / 14,172 / 0.753 | | 0.044 / 3.03 / 13,716 / 0.737 |
| East Troublesome ratio 12.3 / 23.7 / 36.8 h | 0.29 / 0.30 / 0.36 | 0.29 / 0.30 / 0.34 | 0.28 / 0.29 / 0.32 |
| East Troublesome A8 / houses (618) | 3.49 / 74 | 3.51 / 68 | 3.57 / 66 |

By A30's fixed rule M3+H3(2.44)+E1 is **not kept**: East Troublesome moves away from 1 at every mapped time (predicted),
and the first mapped time's overlap falls by more than 0.02 on Marshall (-0.038) and Camp (-0.062) (not predicted). The
last-time ratios move toward 1 on Marshall, Tubbs and Camp, and A8 improves on Marshall and Tubbs with none worse by more
than 0.1. Predictions: Camp 1.05 to 1.30 right (1.13), Camp A8 right, Tubbs 1.0 to 1.4 right (1.09), East Troublesome
0.30 to 0.36 right (0.32), Marshall within 0.05 of A24 wrong (first overlap 0.423 against 0.461, houses 1,455 against
1,750).

What it shows: at the last mapped time three of the four fires are now within 13 % of their real size (Marshall 1.00,
Tubbs 1.09, Camp 1.13), the closest yet. The cost is the first hours: with crown embers counted at the surface rate the
early ember-driven runs (Camp at 3.35 h, 0.07 of real; Marshall's first outline) start too slowly. So E1 is right late and
too weak early. Two faults remain, both now clear: (1) East Troublesome's far reach on 21 October (0.32), untouched by any
setting except crown-rate-inflated spotting; (2) the first hours of the wind-driven fires, which need the embers E1 removes.
Tubbs's house AUC fell to 0.65 with houses at 4,694 against 5,185: fewer embers find the right houses less well.

## A31 (model runs and search): E3 on R91+H3(2.44), and East Troublesome's far reach (29 Nov 2026)

Runs (cuts as H3: Marshall hour 6, Tubbs 17, East Troublesome 27; outputs 9467a88, 2af4229, 9d0f75c; Camp not re-run,
E3 = E0 there). Search tables FireSim 5bd905e from the four A30 runs; gzfire 48d50c0.

| | E0 | A30 (E1) | A31 (E3) |
|---|---|---|---|
| Marshall ratio 2.95 / 15.27 h, first overlap, A8, houses (1,196), AUC | 0.68 / 2.35, 0.461, 2.45, 2,570, 0.837 | 0.74 / 1.00, 0.423, 1.95, 1,455, 0.806 | 0.68 / 0.96, 0.461, 1.89, 1,759, 0.850 |
| Tubbs ratio 42.98 h, 5.5 h outside-share, A8, houses (5,185), AUC | 1.86, 0.18, 4.13, 11,619, 0.753 | 1.09, 0.084 / 0.080, 2.81, 4,694, 0.650 | 1.40, 0.180 / 0.163, 3.30, 10,790, 0.769 |
| Camp ratio 20.08 h, A8 | 1.33, 3.02 | 1.13, 3.03 | = E0 |
| East Troublesome ratio 12.3 / 23.7 / 36.8 h, A8 | 0.29 / 0.30 / 0.36, 3.49 | 0.28 / 0.29 / 0.32, 3.57 | 0.29 / 0.30 / 0.34, 3.51 |

By A31's fixed rule M3+H3(2.44)+E3 is **not kept**, on East Troublesome alone (its last ratio moves from 0.36 to 0.34);
every other clause passes. All run predictions came true. Nearly all embers on Marshall, Tubbs and East Troublesome are
thrown before the wind-event cut, so E3 reproduces A24's H3(2.44) almost exactly: E3 adds nothing over H3, and A30's late
gains on Tubbs came from E1 acting inside the wind event.

Far-reach search: planted checks pass except `ember_far` on T2o (it returns as timber share: canopy 1 to 10 km upwind is
nearly the timber share on the thinned points). T2o names no far-reach term (bootstrap 0.00 for both). T2 names
`crown_far` (+1.82 pooled at L about 1.1 km, bootstrap 1.00; East Troublesome alone +2.89 at L 1 km, 1.07 bits per
reading), but the run session flagged, and I agree, that on T2 this term is partly circular: it is built from the run's
own torched cells, and T2's record-only points (y = -1) by construction have little model crowning upwind. A positive b
at the shortest knot is what that artefact gives. Prediction (b < 0 at 3 km or more) wrong. **No finding.**

What A22 to A31 show together: ten settings (holds, two crown rates, three ember sources, far reach) leave East
Troublesome between 0.32 and 0.44 at 36.8 h unless crown-rate-inflated spotting is on, which breaks Camp. Nothing in the
model's physics as configured reaches East Troublesome's 21 October run, so the next suspect is its **inputs**: (1) the
fuel map (LANDFIRE version and whether it carries the mountain pine beetle-killed lodgepole the fire ran through, as
grey-stage dead canopy rather than live crown), and (2) the wind (HRRR's 10 m wind over the Never Summer and Front Range
crest on the night of 21 October against RAWS records). Both are checks against data, not new settings.

## A32 (search and model runs): beetle-killed lodgepole in East Troublesome's fuels (F1) (29 Nov 2026) — KEPT

Inputs: USFS Insect and Disease Detection Survey (public domain; R2 and R5 all-years files) on the 30 m grid; LANDFIRE
Fuel Rulesets Database for LF 2016 Remap (Master_Fuel_Models_Disturbance_Transition_Remap_Updated_3-22-2022.mdb, table
Master_Rulesets, zone 28 rows recorded under A32 before any run: gz 775c424, 6e58eac). The rules set no canopy values, so
F1 changes surface fuel models only; old moderate and high beetle mortality turns lodgepole TL3 and TU5 into GS1, TU1 or
TL8. 90 % of East Troublesome's changed cells peaked more than 10 years before the fire and sit in the rules' oldest time
class (over 5 to 10 years), as A32 fixed. F1 changes 38.8 % of East Troublesome's burnable cells (mostly TL3 to GS1),
0.70 % of Camp's (re-run), 0.46 % of Marshall's (under 0.5 %, not re-run; approximate, Marshall reads LF 2020 fuels) and
0 % of Tubbs's. Runs FireSim 4ce5f28 and on (outputs 066a77e, 854ac61).

Compressor step (gz 9431757): pooled T2 names `beetle_up` with b = -0.17 at L about 2 km (the predicted sign: the record
burned downwind of beetle-killed stands where the model did not), but bootstrap 0.33 and no transfer; East Troublesome
alone names no beetle term, and its planted beetle checks fail (the beetle columns are confounded with timber and canopy
there). No finding; the prediction held in sign only.

| | E0 | A31 (H3+E3) | A32 (H3+E3+F1) |
|---|---|---|---|
| East Troublesome ratio 12.3 / 23.7 / 36.8 h | 0.29 / 0.30 / 0.36 | 0.29 / 0.30 / 0.34 | **0.39 / 0.46 / 0.52** |
| East Troublesome overlap 12.3 / 23.7 / 36.8 h | 0.272 / 0.256 / 0.277 | 0.272 / 0.256 / 0.266 | 0.355 / 0.393 / 0.420 |
| East Troublesome A8 / houses (618) / AUC | 3.49 / 74 / 0.498 | 3.51 / 68 / 0.498 | 3.10 / 91 / 0.519 |
| Camp ratio 3.35 / 20.08 h, first overlap, A8, houses (16,493) | 0.34 / 1.33, 0.106, 3.02, 14,172 | = E0 | 0.37 / 1.38, 0.122, 3.11, 14,338 |
| Marshall end ratio, first overlap, A8 (A31, not re-run) | 2.35, 0.461, 2.45 | 0.96, 0.461, 1.89 | as A31 |
| Tubbs 42.98 h ratio, 5.5 h outside-share, A8 (A31, F1 changes nothing) | 1.86, 0.18, 4.13 | 1.40, 0.180 / 0.163, 3.30 | as A31 |

By A32's fixed rule, applied to M3+H3(2.44)+E3+F1 against E0, the setting is **kept**, the first since A16:
- last-time ratio: toward 1 on Marshall (0.96), Tubbs (1.40) and East Troublesome (0.52); Camp moves away by 0.05
  (1.33 to 1.38), inside the 0.1 allowed;
- East Troublesome moves toward 1 at every mapped time (0.39, 0.46, 0.52);
- first-time overlap: Marshall 0.461 (equal), Tubbs outside-share 0.180 / 0.163 (not higher), Camp 0.122 and East
  Troublesome 0.355 (better);
- A8 improves on Marshall, Tubbs and East Troublesome; Camp is worse by 0.089, inside the 0.1 allowed.
Predictions: East Troublesome 0.45 to 0.8 right (0.52); its first-time overlap within 0.02 wrong (better by 0.083); the
other fires as A31 right except Camp's small F1 shift. The run session's expectation after reading the rules (F1 would slow
East Troublesome) was wrong: GS1 grass-shrub spreads faster in wind than the TL3 litter it replaces.

Limits stated now: East Troublesome is still about half its real size (383 against 741 km² at 36.8 h), and growth stops
after the hour-27 hold (382.5 to 383.4 km²); Tubbs ends at 1.40; Marshall's F1 effect was not run; F1 rests on survey
sketches with no accuracy assessment and on the rules' oldest time class for stands older than it covers.

**Candidate M4 = M3 + H3(2.44) + E3 + F1** (FireSim flags `--hold-after-event`, `--hold-flame 2.44`, `--ember-source
fuel-after-event`, `--fuel-disturbance ads`). Before the freeze, as planned: 8 or more seeds on all four fires, Marshall
re-run with F1, the baselines (no model, observed-outline growth) on the same scores, then `physics/fire/FREEZE.json`, then
the sealed blind fires.

## A33 (model runs): M4 confirmed on 8 seeds (29 Nov 2026)

Runs FireSim 9ea9f09 (results/a33/: seed_spread.txt, json, README); Tubbs and Camp split 4 + 4 seeds and merged
(scripts/merge_seeds.py, checked on Marshall: the 4 + 4 merge gives exactly the 8-seed A8 and AUC); no run hit the cap;
model code unchanged from A32. Brackets are min / median / max over single seeds.

| Fire | Last-time ratio E0 → M4 | First-time overlap E0 → M4 | A8 E0 → M4 | Houses lit (destroyed) | AUC E0 → M4 |
|---|---|---|---|---|---|
| Marshall | 2.35 → 0.98 [0.93 0.97 1.07] | 0.461 → 0.445 | 2.45 → 1.66 | 2,570 → 1,739 (1,196) | 0.837 → 0.879 |
| Tubbs | 1.86 → 1.41 [1.34 1.39 1.59] | outside-share 0.180 → 0.177 | 4.13 → 2.58 | 11,619 → 10,402 (5,185) | 0.753 → 0.811 |
| Camp | 1.33 → 1.35 [1.30 1.35 1.40] | 0.106 → 0.127 | 3.02 → 2.75 | 14,172 → 14,225 (16,493) | 0.753 → 0.765 |
| East Troublesome | 0.36 → 0.51 [0.49 0.50 0.54] (0.38, 0.45 earlier) | 0.272 → 0.342 | 3.49 → 3.02 | 74 → 103 (618) | 0.498 → 0.530 |

By A33's fixed rule M4 is **confirmed**: every clause of A32's rule passes on the 8-seed figures (Marshall's first-time
overlap is 0.016 under E0, inside 0.02; Camp's last ratio 0.025 further from 1, inside 0.1; East Troublesome toward 1 at
every time; A8 better on all four). All four predicted ranges came true. No single seed passes the whole rule alone (0 of
8): one seed's house and cell probabilities are 0 or 1, so a single seed's A8 is far worse than any ensemble's; without the
A8 clauses 5 of 8 seeds pass, and three fail on Marshall's first-time overlap.

Disclosure on the comparison: A33 fixed E0 at its recorded seeds (3; Tubbs 2), while M4 is scored on 8. A8 rewards a
larger ensemble (smoother probabilities), so part of M4's A8 gain may be seed count, not physics. The area ratios and
overlaps are not affected this way. A34 runs E0 on the same 8 seeds, reported beside M4 before the freeze; it does not
change A33's verdict.

## A34 and A35: equal-seed comparison, baselines, and house survival S1 — KEPT (30 Nov 2026)

A34 (FireSim ee78a61, results/a34/TABLE.md): at equal seeds (8) M4's A8 beats E0 on Marshall (1.656 vs 1.994), Tubbs
(2.575 vs 3.266) and East Troublesome (3.024 vs 3.430) and is worse on Camp (2.745 vs 2.710; house part 1.400 vs 1.354).
A33's verdict stands. Baselines: the circle of the observed final area (it knows the answer; its timing was chosen at A34)
beats both models on East Troublesome (2.715); a constant house probability at each fire's observed loss share scores 1.0
on the house part and beats M4 there on Tubbs (1.700), East Troublesome (1.725) and Camp (1.400), not on Marshall (0.907).
House calibration (FireSim 99a625b): probabilities pile at 0 and 1; of houses inside the mapped perimeter 55 %, 73 %, 51 %
and 79 % were lost, but M4 has no survival once fire reaches a house. Owner's decision (Kyle, 30 Nov, card): calibrate
houses before the blind fires.

A35 (gz 89884f7, FireSim 050816e). Compressor on 300 m blocks of reached houses: **nothing named**; the noise-only twin
named terms (house_flame, wildland_edge), so this search's names are not read. Within fires, more model embers at a house
goes with the model overstating loss more (Marshall, Tubbs, Camp), the opposite sign to the prediction; building density
not named (prediction wrong). No term transfers in three of four folds, so S1 is a single survival share:
P(loss | the model lights the house) = s.

| Fire | House part M4 | S1 (s fitted on the other three) | s used | Brier M4 / S1 / constant | AUC |
|---|---|---|---|---|---|
| Marshall | 0.907 | **0.673** | 0.723 | 0.066 / 0.055 / 0.077 | 0.879 |
| Tubbs | 1.700 | **0.991** | 0.805 | 0.183 / 0.139 / 0.133 | 0.811 |
| East Troublesome | 1.725 | 1.623 | 0.718 | 0.114 / 0.110 / 0.097 | 0.530 |
| Camp | 1.400 | 1.325 | 0.493 | 0.234 / 0.295 / 0.247 | 0.765 |

All four fires: s = 0.712. By A35's fixed rule S1 is **kept**: the house part improves on M4 on all four fires, beats the
constant reference on two (Marshall, Tubbs, the latter by 0.009), and AUC is unchanged. Predictions: Tubbs right; Marshall
better than predicted; East Troublesome (1.62) and Camp (1.33) worse than predicted.

Stated with it: the loss share among reached houses differs a lot between towns (Camp 0.77; the other three 0.25 to 0.29),
so one share is a compromise, and Camp's Brier gets worse under the share fitted elsewhere (expected loss 7,010 against
16,493). East Troublesome stays poor because 557 of its losses are houses the model never reaches (spread, not the house
layer). What sets a town's share (building age and code, defensible space, suppression) is not in open data the model has.

**M5 = M4 + S1 (s = 0.712).** FREEZE.json is regenerated for M5 under A34's terms with these disclosures added.

## A36 blind score of M5 (1 Dec 2026): FAIL

One-time score under A36 to A38, FireSim cdeb124 (spec 3ade862, code 0d44045; `results/a38/TABLE.md`, `score.json`).
- **G3 fails**: median Jaccard 0.201 over five fires (needs 0.51), as A36 predicted. Per fire at the G3 outline (area
  ratio, Jaccard; circle baseline Jaccard): Almeda 3.10, 0.013 (0.000); Lahaina AM+PM 0.51, 0.208 (0.072); Smokehouse
  Creek 0.11, 0.070 (0.053, box edge reached in all 8 seeds); Eaton 3.17, 0.201 (0.000); Palisades 0.33, 0.325 (0.279).
- **House gates not scored** (A1/A3: three blind fires with open damage records, all needing a fourth outside
  California). Read for information only, they would fail G1 (M5 1.28 bits per building pooled against B0 0.71 and
  B2 0.69; against B1 1.36 vs 0.67 on Eaton and Palisades), G2 (median AUC 0.46, below a coin flip on Almeda 0.40 and
  Eaton 0.46) and G4 (count ratio Almeda 0.23, Eaton 1.12, Palisades 0.62); G5 would pass (0.529 observed vs 0.616 mean p).
- A36's prediction that G2 passes was wrong: the house part does not transfer. Calibration AUCs (0.53 to 0.88) did not
  carry to new towns; the model ranks houses no better than chance where it lights them.
- First scoring pass timed NIFC ODA outlines by an edit field (DateCurrent) against SCORING.md; kept in
  `results/a38/pass1_superseded/` (e6fe0c2); only the time field was fixed; verdict unchanged (G3 0.208 then 0.201).
- These five fires are now SPENT for any later blind claim. A new model needs a new, untouched blind set (A2's USGS
  release has 362 fires; using them needs its own amendment naming the split rule before outcomes are read).
- Leads for the next amendment (compressor first, per the 24 Nov directive): house spacing (structure separation, NIST
  IR 8436 radiation reach 9.6 m) and neighbours lost, from the research thread's terms (gridzip-lab PR 29); the
  early-outline overshoot (Almeda, Eaton) against the late undershoot (Smokehouse Creek, Palisades) as a growth-rate
  term over time.

## A39: which houses burn, with house spacing and the model's neighbour loss (1 Dec 2026)

Seven fires, population B: Marshall, Tubbs, East Troublesome, Camp, plus the spent blind fires Almeda, Eaton and Palisades (197,583 buildings; exploration only, not a blind result). Saved M5 8-seed runs only, CPU, no new fire runs. Code: `physics/fire_a39.py` (16efd43, step-halving fix a3e2ef5). Tables: FireSim `scripts/a39_tables.py` (3251944). Results and chart: FireSim `results/a39/` (TABLE.md, search.json, a39.png).

- **Checks: both pass.** Planted check on Eaton (true ssd -0.8 per ln unit): pooled winner [house_canopy, ssd], ssd negative, logistic refit -0.826 (within 30 %). Noise twin (ssd shuffled inside each fire): ssd not named in either pass.
- **Engine change found by the checks.** A test run on the four calibration fires failed the planted check because the robust (MAD) sd collapses on a 0/1 outcome, where most residuals are exactly 0. The search uses the plain Gaussian code. The engine has no Bernoulli code; a logistic refit gives signs, sizes and held-out bits. A Bernoulli code for house loss belongs in the compressor (next step).
- **Offset pass (what M5 misses).** Pooled winner: house_flame (-), house_embers (-), wildland_edge (+), ssd (+). It saves 0.066 bits per reading, against 0.063 for the best of 19 block-shuffled nulls. **Leads by A39's rule: house_flame (negative: where M5's flame at the house is long, fewer houses are lost than M5 says) and ssd (positive: more space, more loss than M5 says).** ssd keeps its sign on 7/7 fires and lowers held-out bits on 5/7; house_flame keeps 6/7 and lowers 5/7. house_embers is named, 7/7 sign, but lowers bits on only 3/7. ssd_close is not named (sign negative 7/7). Model neighbours-lost is not named (bootstrap 0.20).
- **No-offset pass.** Same winner, all positive. No leads: ssd lowers held-out bits on 4/7, house_flame keeps its sign on 5/7, and model neighbours-lost is not named (it keeps its sign 7/7 and lowers bits on 6/7, but bootstrap is 0.20).
- **Prediction against outcome.** The sign of ssd is the opposite of the prediction (closer houses losing more). Predicted model neighbours-lost lead: no. ssd_close named: no. Spacing-only beats M5 on held-out bits on 5/7 (predicted ≥ 5: yes) and B0 on 3/7 (predicted ≥ 4: no). It beats B1 on 1/3 and B2 on 3/7.
- **Most likely cause of the ssd sign, an outcome leak.** The footprints are Overture 2026-11-18.0, which postdates every fire. Destroyed buildings that were not rebuilt have lost their footprints, so a lost house's measured gap to the "nearest other building" grows. Records with no footprint within 15 m were lost at 0.30-0.96 against 0.08-0.28 with one (Camp: 41 % have none). The same leak explains ssd_close's negative sign. The ssd lead is not used until SSD is remeasured on pre-fire footprints. Overture releases from 2024 predate Eaton and Palisades; older Microsoft building footprints predate the others.
- **Per fire, held-out bits per building (spacing-only / M5 / B0):** Marshall 0.463 / 0.280 / 0.595; Tubbs 0.521 / 0.573 / 0.693; East Troublesome 0.492 / 0.808 / 0.628; Camp 1.456 / 1.132 / 1.216; Almeda 0.733 / 0.808 / 0.696; Eaton 0.680 / 1.458 / 0.675; Palisades 0.847 / 1.134 / 0.800. Spacing-only here uses the no-offset named terms, including two model-derived terms (flame, embers).
- **Diagnostic (uses the outcome, never a lead).** The observed share of neighbours lost within 30 m correlates 0.59-0.94 with loss. The model's version correlates with it only 0.04-0.53: M5's house-to-house cascade is not where the real one was.
- **Nulls and limits.** year_built left out (no open year built). Model neighbours use each building's mean lighting minute (per-seed minutes not saved). B0-B2 are in-sample on the calibration fires. The first search output (logistic divergence on East Troublesome) is kept in `results/a39/run1_diverged/`.

## Bernoulli (0/1) code for house loss: checks before use (1 Dec 2026)

`physlib/bernoulli.py` codes 0/1 readings directly: logit P = offset + a constant per fire + b · terms. Structure bits are the engine's, parameters cost 0.5 log2 n + 2 bits each, and residual bits are -log2 P. It is a beam search with backward elimination, plus leave-one-group-out held-out bits. It answers A39's finding that the Gaussian code's robust sd collapses on 0/1 residuals. Checks: `physics/bernoulli_checks.py`, results in `results/physics/bernoulli_checks.json`.
- Planted (20 synthetic sets, n = 20,000, six terms with one look-alike pair, three groups, random offset; one known term with |b| from 0.15 to 0.8): named with the right sign and within 30 % on **20 of 20** (largest size error 16 %, median 2.4 %). Pass.
- Noise twin (the planted column shuffled): not named on **20 of 20**; on y with no term at all, nothing was named on **20 of 20**. Pass.
- Gaussian unchanged: `engine.py` is byte-identical to 34832fc, and `engine.search` on 10 Gaussian sets gives the same winners and bits with or without the module loaded. Pass.
- Nulls and limits: no failure seen in 20 sets, so the miss rate below 30 % size error has not been measured more finely than "under 1 in 20". The parameter cost is the engine's approximate rule, not the exact rounded code. Held-out bits are unclipped.

## A40: house spacing re-measured on outlines mapped before each fire (1 Dec 2026)

Five fires: Marshall, East Troublesome, Almeda, Eaton, Palisades. **Tubbs and Camp: no pre-fire outlines, left out.** Every Microsoft outline in their boxes comes from imagery captured after the fire (Camp 12 Dec 2018, Tubbs 2019-2020), the June 2018 release-1 files are no longer public, and no Overture release predates them. Search: `physics/fire_a39b.py`, which is A39 unchanged but with the Bernoulli code; the code passed its own checks first (see the section above). Results: FireSim `results/a40/` (TABLE.md, search.json, a39_outlines_5fires.json, a40.png, DOWNLOADS.jsonl).

- **Outlines.**
  - Eaton and Palisades: Overture 2024-12-18.0, from the Fused mirror on Source Cooperative (Overture's buckets keep two months). The newest source update is 2024-11-29/30, before the 7 Jan 2025 ignition.
  - Marshall and Almeda: Microsoft US Building Footprints release 2, captured 2018-10 to 2019-10, plus release-1 outlines.
  - East Troublesome: Microsoft release 1 only (June 2018, imagery undated).
  - Microsoft outlines were kept only if the capture range ends before ignition, or if they are release 1 (released before every one of these fires).
  - All are ODbL 1.0, and every download is logged with its licence.
  - Change from A40 as written: it named the 2018 Microsoft release, whose files are no longer public. The legacy release-2 files keep the release-1 outlines, so those were used.
- **Joined share (damage points with an outline within 15 m), A40 vs A39.** Marshall 97.1 % vs 99.9 %; East Troublesome 90.0 % vs 94.8 %; Almeda 98.5 % vs 98.1 %; Eaton 99.7 % vs 99.6 %; Palisades 99.4 % vs 94.9 %.
  - Predicted: at least 90 % on every fire. **Met** (East Troublesome is exactly 90.0 %).
  - More telling: A39's gap in loss rate between records without an outline and records with one (30-91 % vs 8-20 %) is gone. With pre-fire outlines it is 7-28 % vs 9-24 %.
- **Checks: pass.**
  - Planted ssd -0.8 on Eaton: ssd named, -0.81 refit on the fire alone.
  - Noise twin: shuffled ssd not named in either pass.
- **ssd turns negative.** Offset pass -0.451 (closer houses lose more than M5 says); no-offset pass -0.361.
  - On the same five fires, with the same code and A39's 2026 outlines, it is +0.525 and a lead.
  - The outline source alone flips the sign. **A39's positive sign was the post-fire outline artifact.**
  - Predicted "turns negative and stays a lead": the sign is met. **The lead is not.** Pre-fire ssd keeps its sign on 3 of 5 fires alone and lowers held-out bits on 2 of 5.
  - So closer-houses-lose-more is the pooled direction, but it does not hold fire by fire yet.
- **Leads.** Thresholds are A39's 6 of 7 and 5 of 7, scaled to five fires: 5 and 4. This was fixed after a first run that used the 7-fire counts, kept in `run1_fixed_thresholds/`; that run's lead column was all "no" for that reason.
  - Offset pass: **house_embers (negative)** is a lead: where M5 drops many embers, fewer houses are lost than M5 says. It keeps its sign on 5 of 5 and lowers held-out bits on 4 of 5. It is a lead on both outline sets.
  - No-offset pass: no leads. The model's neighbours-lost is named, positive, with its sign on 5 of 5, but lowers held-out bits on only 3 of 5.
- **Held-out bits per building, spacing-only (fire constants + building_density, ssd, model neighbours-lost) / M5 / B0:**

  | Fire | Spacing-only | M5 | B0 |
  |---|---|---|---|
  | Marshall | 0.426 | 0.280 | 0.595 |
  | East Troublesome | 0.533 | 0.808 | 0.628 |
  | Almeda | 0.694 | 0.808 | 0.696 |
  | Eaton | 0.608 | 1.458 | 0.675 |
  | Palisades | 0.840 | 1.134 | 0.800 |

  - Spacing-only beats M5 on 4 of 5, B0 on 4 of 5, B1 on 2 of 3 and B2 on 4 of 5.
  - It does better than with the 2026 outlines on Eaton, Almeda and Palisades, and worse on East Troublesome.
- **The sandbox and this result.**
  - Sandbox H6 (FireSim 0c1e9e5) found that deleting destroyed houses' outlines flips the slope only near 80 % missing. Here the flip happens on fires with 0.1-8 % missing.
  - So the post-fire outline sets differ from the pre-fire ones in more than deleted houses: rebuilt or redrawn neighbours, cleared lots, and outlines merged or re-traced by the source.
  - The direction is decided by the pre-fire outlines. The mechanism is wider than H6's model.
- **Nulls and limits.**
  - Two fires are lost (Tubbs, Camp).
  - SSD levels differ by source: Microsoft traces from imagery, OSM is hand-drawn. Each fire uses one source.
  - The Bernoulli null permutes y inside each fire, a weaker null than A39's block shuffle.
  - A40 changes no model.

### A40 correction: the model's neighbours-lost, untimed (1 Dec 2026)

A39 and A40 defined the model's neighbours-lost two ways: for a house the model lit, the share of neighbours it lit *earlier*; for a standing house, the share lit at all. The record's version is untimed (the share of neighbours lost at all). Sandbox H5 (FireSim `sandbox/REPORT.md`) shows the timed form gives a low signal to the first houses of a cascade and a high signal to standing houses ringed by burned ones. So A39's 0.04 to 0.53 diagnostic mixed two definitions.

Recomputed untimed: the share of model buildings within 30 m that the model lit at all, seed mean, on the saved M5 runs. Table: FireSim `results/a40/NEIGHBOURS_UNTIMED.md`; script `scripts/a40_neighbours_untimed.py`. The outline source changes only SSD, not these columns.

| Fire | Untimed model vs record | Timed (A39) vs record | Untimed model vs loss | Timed vs loss |
|---|---|---|---|---|
| Marshall | +0.58 | +0.47 | +0.51 | +0.42 |
| Tubbs | +0.42 | +0.33 | +0.26 | +0.20 |
| East Troublesome | +0.05 | +0.04 | +0.02 | +0.02 |
| Camp | +0.71 | +0.53 | +0.41 | +0.31 |
| Almeda | +0.07 | +0.09 | +0.04 | +0.08 |
| Eaton | +0.00 | +0.05 | -0.02 | +0.04 |
| Palisades | +0.29 | +0.24 | +0.24 | +0.21 |

- Untimed is higher on the four calibration fires and Palisades (by 0.05 to 0.18).
- It is near zero on East Troublesome, Almeda and Eaton: there, M5's lit clusters are not where the real losses clustered. The timing definition does not explain that.
- The A39 and A40 searches used the timed column. A rerun of the house search with the untimed column was not done here (not asked); it is the obvious next check.

## A43 step 2: the fire's reach through towns, compressor (2 Dec 2026)

Exploration on the seven fires' saved M5 runs. No model change. Search: `physics/fire_a43.py`, which is
`fire_a39b.py`'s method unchanged: Bernoulli code, offset and no-offset passes, 19 within-fire permutation nulls, 30
block-bootstrap re-searches, leave-one-fire-out held-out bits, and A39's lead rule (sign kept on at least 6 of 7 fires,
held-out bits lowered on at least 5 of 7).

Results are in FireSim `results/a43/compressor/` (TABLE.md, search.json, a43_terms.png). The tables come from FireSim
`scripts/a43_terms_tables.py`: the A40-correction tables plus the new readings.

**New terms** (`physlib/terms.py` URBAN_FIRE, each with its formula, meaning and source):
- **urban_path:** share of FBFM 91 cells on the straight line from the ignition to the house. Source: Moran et al. 2025,
  IJWF 34 WF24132 (Rothermel systems treat towns as non-burnable).
- **urban_path_u1:** the same share, counting only the cells U1 would burn as FM9.
- **fm9_crossing:** ln(1 + hours an FM9 front needs to cross those cells). FM9 head rate at the fire's first-12-hour mean
  wind and dead moisture: Marshall 5.7, Tubbs 7.8, East Troublesome 1.8, Camp 3.4, Almeda 6.2, Eaton 6.1,
  Palisades 4.7 m/min.
- **house_neighbours_any:** the model's untimed neighbours-lost (the A40 correction), in place of the timed column.
- The distance to the nearest burnable non-urban cell is **A35's wildland_edge**, already in the library. Recomputed, it
  equals the table value on every calibration building, and agrees within 1 m on 89 to 96 % of blind-fire buildings.
  The blind tables read the nearest Overture point's cell.

**Checks: pass.**
- Planted check: +0.8 per sd of urban_path on Eaton. urban_path is named; refit on the fire alone gives 0.79 per sd.
- Noise twin: no urban term is named in either pass.

**Offset pass (what M5 misses): nothing named.**
- The real winner saves 0.144 bits per reading. The 19 nulls save up to 0.397.
- Cause: permuting y inside a fire breaks y's alignment with M5's offset, so a null search recovers more than the real
  one. In this pass the null cannot certify anything. That is a property of the method; I did not change it after
  seeing the result.
- Read as diagnostics only:
  - urban_path_u1 sits in the winner (bootstrap 0.90) with a **negative** coefficient.
  - urban_path lowers held-out bits on 6 of 7 fires (East Troublesome −0.11, Almeda −0.07, Eaton −0.12, Camp −0.08 bits
    per house). It keeps its sign on only 5 of 7, so even without the null problem it would not be a lead.
- **The direction is the opposite of a reach shortfall:** where more town lies between the ignition and the house, fewer
  houses were lost than M5 says. That fits A40's negative house_embers (M5 over-loses town interiors). It does not fit
  M5 failing to reach houses behind towns.

**No-offset pass (which houses burn, from these readings alone).**
- Named: building_density, ssd_close (−), urban_path_u1 (−4.4), house_neighbours_any (+2.1).
- **Lead: house_neighbours_any only.** Sign kept on 6 of 7, held-out bits lowered on 6 of 7; Eaton is the miss, at
  +0.36 bits per house.
- urban_path_u1 keeps its sign on 5 of 7 and lowers held-out bits on 5 of 7. It misses the lead by one fire on sign.
  - It helps most on Camp (−0.24).
  - It hurts Palisades (+0.43) and East Troublesome (+0.09).
- fm9_crossing is not named in either pass. It lowers held-out bits on 3 of 7 (offset) and 4 of 7 (no offset).
- wildland_edge is not named in either pass, on 4 of 7 in both.
- The named terms together, fitted on six fires and scored on the seventh, beat M5 on 5 of 7 fires (East Troublesome,
  Almeda, Tubbs, Eaton, Palisades) and B0 on 4 of 7.

**Fires that matter most.**
- East Troublesome: almost no town on its lines (mean FBFM 91 share 0.008). The urban terms help with the offset
  (−0.08 to −0.11) and hurt without it. With so little town, the path share here is mostly a proxy for direction and
  distance from the start outline's centroid.
- Almeda: half of each line is town (mean 0.50). urban_path helps a little with the offset (−0.07); urban_path_u1 hurts
  (+0.16). Almeda's M5 errors are dominated by the dead-or-runaway seeds (A43 step 1), not by house-level readings.
- Eaton: urban_path −0.12 with the offset. Untimed neighbours help most there with the offset (−0.86) and hurt without
  it (+0.36).

**Reading.**
- **No urban reach term pays as a lead.**
- The house errors do not say that M5 under-reaches houses behind towns. Where they lean, they say the opposite.
- U1b's case therefore rests on its sandbox (U5 and U6) and on Almeda's dead seeds (reach), not on the house errors.
- The untimed model neighbours-lost becomes a lead on its own (no offset). That is the first search with the A40 correction,
  and it passes A39's lead rule on the seven fires.

**Nulls and limits.**
- The offset-pass null is unusable (above).
- Straight lines are not fire paths: the fire runs with the wind and around barriers.
- East Troublesome's line starts at the centroid of its start outline.
- The FM9 rate is one number per fire, at the ignition cell.
- On the Tubbs fold, some single-term offset fits diverge (held-out bits +19 and +25 for building_density and ssd);
  these are shown, not removed.
- EVT is LANDFIRE 2016 on every fire.

## A41: M5 + N1, a house-to-house step from research, on the seven fires — NOT KEPT (4 Dec 2026)

Exploration: all seven fires were seen before (four calibration, three spent blind). FireSim runs: the FREEZE command
(model code 52a2c69) plus `--neighbour-kernel nist`, 8 seeds, one seed per run, CPU, 115-minute cap
(`results/a41/run.sh`, finished 4 Dec 16:45Z). Scorer: FireSim `scripts/a41_score.py` (M5 scored through it equals
A38's stored M5 exactly). Results: FireSim `results/a41/` (TABLE.md, summary.json, a41.png, RUNLOG.md). Sandbox H7 and
H8 are in FireSim `sandbox/REPORT.md` (H7 passed; H8's prediction failed).

**Keep rule (fixed before any run): not met.**
- House part of A8 better on at least 5 of 7 fires: **3 of 7** (Marshall, Eaton, Palisades). Not met.
- Median house AUC rises by at least 0.05: 0.621 → 0.688 (+0.067). Met, but only because the median fire changes
  (Palisades sits at the median under N1). The median of per-fire changes is +0.002.
- Median Jaccard falls by no more than 0.02: 0.407 → 0.407. Met.

**Per fire (M5 → N1).** House part: lower is better, 1 = no better than the fire's own loss rate. Area ratio: model
burned area over the mapped area of the scored outline at its time (seed mean). Houses: expected lost (sum of p) against
recorded destroyed, on the scored population.

| Fire | House part | AUC | Jaccard | Area ratio | Expected lost (recorded) |
|---|---|---|---|---|---|
| Marshall | 0.671 → 0.657 | 0.879 → 0.890 | 0.445 → 0.430 | 0.71 → 0.81 | 1239 → 1457 (1196) |
| East Troublesome | 1.622 → 1.641 | 0.530 → 0.524 | 0.407 → 0.407 | 0.51 → 0.50 | 73 → 66 (618) |
| Almeda | 1.272 → 1.316 | 0.428 → 0.430 | 0.013 → 0.011 | 3.10 → 3.86 | 2126 → 1908 (2402) |
| Tubbs | 0.911 → 1.023 | 0.811 → 0.756 | 0.544 → 0.539 | 1.41 → 1.42 | 7408 → 6787 (5185) |
| Camp | 1.140 → 1.276 | 0.765 → 0.756 | 0.432 → 0.449 | 1.35 → 1.32 | 10130 → 9556 (16493) |
| Eaton | 2.449 → 2.251 | 0.413 → 0.459 | 0.201 → 0.202 | 3.17 → 3.25 | 39168 → 35308 (9419) |
| Palisades | 1.430 → 1.298 | 0.621 → 0.688 | 0.325 → 0.327 | 0.33 → 0.33 | 7344 → 5259 (6845) |

**Prediction against outcome.**
- "N1 kept": no.
- "Biggest gains on Eaton and Palisades (dense towns)": yes. They are the only blind fires where N1 helps, and the two
  largest gains (−0.20 and −0.13).
- "Little change on East Troublesome": yes (+0.02).
- N1 hurts Tubbs (+0.11) and Camp (+0.14), both fires with big town losses. So "dense town" does not by itself say
  where N1 helps.

**What N1 does and does not change.**
- Where the fire goes is almost untouched: Jaccard moves by at most 0.016 and the area ratio by under 0.1, except
  Almeda (3.10 → 3.86, the runaway seeds of A43 step 1).
- N1 mostly lowers the number of houses lost (5 of 7 fires), with a reach of about 10 m instead of M5's 30 m. That
  helps where M5 over-loses (Eaton, Palisades) and hurts where it under-loses (Camp, 0.61 of the recorded count).
- Eaton's houses-lost count is still about four times the record under both, and its house part stays above 2.
  M5's Eaton error is mostly reach and size (area ratio 3.2 at 4.8 h), not the house step.
- East Troublesome loses 0.12 of its recorded houses under both: the fire reaches half the mapped area. No house step
  can fix that.
- Neighbours lost, model against record (untimed, calibration fires): Marshall +0.57 → +0.60, East Troublesome
  +0.04 → +0.02, Tubbs +0.39 → +0.33, Camp +0.57 → +0.53. N1 does not bring the model's cascade closer to the record's.

**Nulls, failures and disclosures.**
- The rule fails on its first part. The AUC part passes only on the median-of-medians reading. It is shown, but
  it is not a gain.
- Eaton seed 2 hit the 115-minute cap at simulated hour 63.7 and was rerun whole. Eaton seed 6 was stopped by the memory
  watchdog (2 Dec 17:07Z, another session's WindSim benchmark took WSL memory) and was rerun whole. Each rerun used the
  same seed number, so the same random draws; only wall time differed. No M5 seed was capped on any fire.
- Pauses: WSL compaction (1-2 Dec), a planned InSAR memory window (3 Dec 09:00-21:00Z), and a refusal at the run's own
  seal (3 Dec 21:00Z). The seal was then widened (4 Dec) to the U1 option files, which the A41 command does not use.
  This was checked, not rerun. Eaton seeds 6-7 and every Palisades seed ran at a commit carrying that code. The
  scorer's seal was widened the same way.
- Tubbs has no in-window outline other than GeoMAC, so it is scored at the GeoMAC outline.
- The exponent 4 and the downwind growth in N1 are stated choices, not sourced constants.
- Every fire here is spent, so this is exploration only.

**Reading.** A house-to-house step from research does not fix M5's house errors. Those errors lie in reach and size:
Eaton and Almeda burn about three times the mapped area, East Troublesome and Palisades about a third. U1b (A44,
held) tests reach through towns.

## A45 step 1: where M5's spread goes wrong, cell by cell (4 Dec 2026)

Exploration on the saved A41 M5 runs: no model change and no fire run. Tables: FireSim `scripts/a45_cell_tables.py`.
Search: `physics/fire_a45.py`. Terms: `physlib/terms.py` SPREAD_A45, each with its formula, meaning and source. Results:
FireSim `results/a45/` (TABLE.md, search.json, a45_terms.png, area24.json).

**Set-up**
- Each fire is scored at the outline and time A41 used.
- One row per (30 m cell, seed), so each cell's weight is its seed-mean burn probability.
  - Over side: the cells a seed burned. y = 1 if over-burned (the map did not burn it), 0 if agreed.
  - Miss side: the mapped cells. y = 1 if missed (the seed did not burn it), 0 if agreed.
- Up to 10,000 rows per side per fire.
- Bernoulli code with fire constants and no offset. 19 within-fire permutation nulls, 30 bootstrap re-searches on
  3 km blocks, leave-one-fire-out held-out bits.
- z0 is WRF v4.6.1 VEGPARM.TBL MODIS Z0MAX for the LANDFIRE EVT lifeform. The table was opened and saved as FireSim
  `docs/sources/wind/wrf_vegparm_modis_z0.txt` (public domain).
  - Values: forest and town 0.5 m, cropland 0.15, grass 0.12, shrub 0.05, barren 0.01.
  - The lifeform-to-class match is my choice, not WRF's.
- Arrival grids are saved for every fire.

**Checks: pass on both sides.**
- Over side: wind_arrival planted at +0.8 per sd on Camp is named, and refits at 0.80.
- Miss side: fuel_timber planted at +0.8 per sd on Marshall is named, and refits at 0.83.
- Noise twins name nothing.
- The permutation nulls save 0.0000 bits per reading. The real winners save 0.078 (over) and 0.158 (miss).

**Over side (where the model burned too much).**
- Pooled winner, all named: wind_window (−), fuel_shrub (−), spot_origin (−), rh_arrival (+), rh_window (−).
  None of these is a lead.
- **Leads by A45's rule:**
  - **wind_arrival (−):** 5/7 on sign, 5/7 on held-out bits. Over-burned cells had *weaker* model wind at arrival
    than agreed cells. East Troublesome and Eaton go the other way; on both, the term costs about +0.66 bits per cell
    held out.
  - **roughness (+):** 5/7 and 5/7. Over-burning is more likely on rough ground (forest or town, z0 0.5 m).
  - **slope (−):** 5/7 and 5/7. Over-burning is more likely on flatter ground.
- None of the three is in the pooled winner, and their bootstrap shares are 0.43, 0.00 and 0.00. They pass the
  rule as written but are not named.

**Miss side (where the model did not reach).**
- Pooled winner, all named: wind_window (−), roughness (−), canopy_cover (+), fuel_urban (+), ign_distance (+).
- **Lead: fuel_urban (+).**
  - Sign kept on 7/7, held-out bits lowered on 6/7, bootstrap 1.00, coefficient +2.9.
  - Mapped town (FBFM 91) cells are where the model's fire did not reach.
  - Missed share, town cells against other cells: Marshall 0.90 vs 0.32, Almeda 0.97 vs 0.75, Tubbs 0.72 vs 0.08,
    Camp 0.60 vs 0.28, Eaton 0.54 vs 0.30, Palisades 0.92 vs 0.64.
  - East Troublesome is the miss (no town in its outline).
  - Partly built in: M5 cannot burn FBFM 91 and reaches a town cell only where its front crosses it. The term still
    measures how much of each fire's miss is town.
- ign_distance (+) keeps its sign on 7/7, but lowers held-out bits on only 3/7: the misses grow away from the start.
- wind_window is named but lowers held-out bits on 0 of 7: it fits each fire's own wind level and does not transfer.
- fuel_timber (−) keeps its sign on 5/7 and lowers bits on 4/7. Timber cells are missed *less*, not more.

**Prediction against outcome.**
- "Wind over high-roughness (developed) cells leads for over-burned": **no.**
  - wind_x_roughness lowers held-out bits on 1/7, wind_x_developed on 1/7.
  - Wind alone leads with the opposite sign: over-burning is more likely where the model's wind was weaker.
  - Roughness leads on its own (+).
- "Spot-fire origin leads for over-burned": **no.** It is named but negative (spot-reached cells are over-burned
  *less*), and lowers held-out bits on 2/7.
- "Timber fuel group leads for missed": **no.** Its sign is negative.
- **Not predicted: town cells lead for missed.** This is the reach-through-towns question A43/A44 asked.
  - It is the opposite of A43 step 2's house-level reading (houses behind towns were lost *less* than M5 says).
  - The two can both hold. At outline scale M5 does not burn town cells the map burned. At house scale, M5 over-loses
    the houses it does reach.

**24 h area (disclosure, not a gate; FireSim `results/a45/area24.json`).**
- Each incident figure's page was opened. M5 area against that figure, at the figure's time after the start:

| Fire | Figure | Ratio near 24 h | Ratio at the scored outline |
|---|---|---|---|
| Marshall | 6,000 ac at 22.9 h (run ends at 14 h) | 1.02 | 0.71 |
| East Troublesome | 170,000 ac at 26.6 h | 0.54 | 0.51 |
| Almeda | 2,500–3,000 ac at 13.3 h (none near 24 h) | 5.0 | 3.10 |
| Tubbs | 25,000 ac at about 20 h or earlier | 1.74 | 1.41 |
| Camp | 70,000 ac at 23.5 h | 1.79 | 1.35 |
| Eaton | 10,600 ac at 22.5 h | 2.20 | 3.17 |
| Palisades | 11,802 ac at 25.3 h | 0.91 | 0.33 |

- **Palisades' undershoot is not seen at 24 h.**
  - The scored WFIGS outline at 20.0 h maps 96 km² (about 23,700 ac). That is twice CAL FIRE's 11,802 ac five hours
    later.
  - So that outline's time stamp probably runs ahead of its shape. A45's "too small both ways" reading is solid for
    East Troublesome and not for Palisades.
- The outline's time field needs checking before any Palisades size claim.

**Nulls and limits.**
- No term passes A45's rule and is also named, except fuel_urban.
- The over-side leads are weak: 5/7 each, with tiny held-out gains on most fires.
- spot_origin is a reading of the arrival grid (steepest-descent basins), not an ember log. Most burned cells are
  spot-rooted (0.46 to 0.98 per fire), so it is close to "far from the start".
- Arrival-hour wind, RH and hour of day exist only on the over side.
- z0 by lifeform cannot separate town from forest; wind_x_developed covers towns.
- Fuels are LANDFIRE FBFM40 before FireSim's fuel-disturbance rules. EVT is LANDFIRE 2016.
- fuel_slash is constant on six fires. A sign-count bug first scored it a miss-side lead; I fixed it to "constant
  keeps no sign" and recounted from the stored signs before writing this.
- The Bernoulli search does not enforce one term per group.
- Rows are not independent. The fold and bootstrap results carry the evidence, not the row counts.
- **Correction to A41's TABLE.md:** the calibration fires' km² were 9× too small, because I used the 10 m cell
  instead of the 30 m grid the arrival grids are saved on. Area ratios and every A41 FINDINGS number are unchanged.
  Fixed and rescored the same day.

**Reading.**
- The step-1 terms say where the model misses, and that is in towns.
- They do not show a high-wind overshoot over rough ground.
- Step 2 (a candidate setting) would take U1b-type town burning as its lead. A44 already holds that run, which waits
  on the owner's word.

## A46 pass 1: town-fire readings against M5's house errors (5 Dec 2026)

Exploration on the saved M5 runs; no fire run. Tables: FireSim `scripts/a46_tables.py` (388f778), runs/a46_tables (all
population-B rows, seven fires) and runs/a46_tables_ca (only rows joined to a DINS inspection within 15 m, four fires).
Search: `physics/fire_a46.py` as written in A46. Results: `results/a46/search.json`, logs `results/a46_all.log`,
`results/a46_ca.log`. Heights: 6.0 m on every building (`h_filled` = 1); no pre-fire height source was on the device
when the tables were built.

**All seven fires (URBAN_A46, M5 offset, thin 1).**
- Checks pass: planted house_embers on Eaton is named and refits at 0.81 per sd; the noise twin names nothing.
- Pooled winner: rad_dose (−1.88), ember_pile_crit (+2.13), shelter (−2.11), lee_cavity (+0.51), canopy_ring (+2.01).
- **Lead: canopy_ring (+)**: lowers held-out bits on 7 of 7, keeps its sign on 5 of 7, bootstrap 0.63. Houses with more
  canopy 30 to 100 m away were lost more than M5 says (Knapp 2021's ring).
- Near misses: gap_regime_far lowers bits on 6/7 but keeps sign on 4/7; ember_pile_crit and density_100 5/7 and 4/7.
- Predictions: house_embers is **not** a lead (lowers bits on 1/7, sign negative pooled); nbr_lit_100 is not (4/7);
  rad_dose is in the winner with a negative sign and lowers bits on 4/7; shelter's sign is unstable (2/7), as predicted.
- **The null is not usable as written.** The 19 within-fire permutations of y keep M5's offset, so the permuted y no
  longer fits it and terms that track the offset (neighbour counts, radiation) save 3.9 bits per reading against the
  real winner's 0.067. "Named" is therefore false for every term. The lead rule does not use the null; it stands.
  A null that shuffles the readings instead of y is the fix for the next pass.

**California pass (CA_A46, DINS rows only).**
- **Planted check fails**: roof_wood planted on Eaton is not named; its refit there is 1.68 per sd (wood roofs are 0.4 %
  of Eaton's DINS rows, too few to carry a planted signal). Under A46 no lead can count.
- The pooled winner is five "Unknown" indicators (bits saved 0.86 per reading against a null maximum of 0.01).
  Inspectors code features Unknown on destroyed houses, so this is the outcome leaking through missingness, as A46
  said beside the rule. It is not a material effect.
- Read alone, roof_wood lowers held-out bits on 4 of 4 but keeps its sign on 2 of 4.

**Reading.** Outlines alone do not give a house-to-house signal M5 lacks, apart from vegetation 30 to 100 m out. The
California materials cannot be read through DINS with these rows. Pass 2 (M5+U1b offset) is not worth running as a
separate test: U1b is not kept (A44, FireSim `results/a44/TABLE.md`). Real heights (FEMA USA Structures NGA heights on
Marshall, Eaton, Palisades; pre-fire lidar for the other four, being checked) are the next input; shelter, lee_cavity
and the λf terms are the ones a fixed 6 m height blunts.

## A47 sandbox (5 Dec 2026, 5 PM ET): LF1 and IG1 both fail their fixed rules; what each did

FireSim `sandbox/lf_ig.py`, `results_lf_ig.json`, chart `sandbox/a47_lf_ig.png` (commit after c-a47). CPU, minutes.
- LF-S1 (green fields around a cured corridor): rule 1 FAILS: outside/strip burned area 0.52 to 0.63 with LF1 on (8 of
  8 above 0.25), against 6.3 to 6.7 with green fields treated as cured (an 11-fold cut). Rule 2 passes (head 5 km down
  the corridor 96 vs 94 min, +2 %). Rule 3 passes (all-false mask bit-identical on 8 seeds). Reading: what still burns
  outside is mostly ember spot fires landing in green GR2 and creeping (green GR2 head rate 0.9 m/min vs 50 at herb 30 %);
  M5's ember ignition does not depend on live moisture. Lead for the next setting: gate ember ignition on the receiving
  cell's live state (a published ignition-probability form to be found first), not a smaller green rate.
- IG-S1 (2-cell TL3 patch in town): rule 1 FAILS as a scene check: 0 of 32 point-ignition seeds survive (target 10 to
  60 %; Almeda's real seeds survived 2 of 8), so this scene is harsher than Almeda. Rule 2 passes: r_ig = 250 m, 31 of 32
  survive (97 %). Rule 3 FAILS narrowly: continuous GR2 median 167 ha at r_ig = 0 vs 158 ha at 250 m (5.5 % apart vs 5 %).
- Neither setting goes to the fires under A47. Research note on satellite live fuel moisture (NDVI, NDMI, relative
  greenness, licences): FireSim `docs/research/A47_live_fuel_moisture.md`.

## A46 pass 1b and pass 2: real heights, the readings null, M5 and U1b offsets (6 Dec 2026)

Exploration on saved runs; no fire run, no model change. Tables: FireSim `scripts/a46_tables.py --heights`
(runs/a46h_tables, runs/a46h_tables_ca). Search: `physics/fire_a46.py --null=readings --thin=auto`, results
`results/a46/search_h.json`, logs `results/a46h_<lib>_<offset>.log`.

**Heights (share of house rows; median of the real heights).** Pre-fire USGS 3DEP lidar (FireSim
`scripts/lidar_heights.py`: 90th percentile of first-return surface minus ground per outline, points flown before
ignition), then FEMA USA Structures NGA heights within 10 m, else the 6 m fill.
| Fire | Lidar | USA Structures | Fill | Median real height |
|---|---|---|---|---|
| Marshall | 96 % | 0 | 4 % | 7.9 m |
| Palisades | 93 % | 0.3 % | 6.5 % | 7.3 m |
| Eaton | 97 % | 0.2 % | 2.8 % | 5.6 m |
| East Troublesome | 87 % | 0 | 13 % | 6.8 m |
| Tubbs | 89 % | 0 | 11 % | 6.3 m |
| Camp, Almeda | 0 | 0 | 100 % | (no pre-fire lidar in EPT) |
Tubbs's first heights were in US survey feet (Sonoma 2013 projects; median 19.4 m); converted and rerun.

**The null now works.** Shuffling the readings within each fire (y and offset kept) saved 0.000 bits per reading in
all 19 permutations on every search, so "named" is readable again (pass 1's y-permutation null saved 3.9).

**All seven fires, M5 offset (pass 1b).** Checks pass (planted house_embers on Eaton refits at 0.81 per sd; noise twin
names nothing). Winner rad_dose (−), house_embers, ember_pile_crit (+), shelter (−), lee_cavity; 0.062 bits per reading.
Named: rad_dose, ember_pile_crit, shelter. **Lead: canopy_ring (+) only**, as in pass 1: lowers held-out bits on 7/7,
keeps sign on 5/7. house_embers is still not a lead (1/7); shelter's sign is still unstable (2/7) on M5.

**All seven fires, U1b offset (pass 2).** Checks pass (planted refit 0.80). Winner nbr_lit_100, rad_dose, rad_dose_wood,
ember_pile_crit, canopy_ring; 0.032 bits per reading (U1b already explains part of what M5 missed). Named:
canopy_ring, ember_pile_crit, rad_dose_wood. **Leads: canopy_ring (+) 7/7 lower, 5/7 sign, bootstrap 1.0;
gap_regime_far (+) 7/7, 5/7; density_100 (−) 5/7, 5/7; shelter (+) 5/7, 5/7.** With real heights and the U1b offset,
shelter keeps one sign on 5 of 7 fires; on M5 it did not.

**California, DINS rows (both offsets).** The planted roof_wood check fails again (refit 1.68 and 1.53 per sd: wood
roofs are too rare on Eaton's DINS rows to carry a planted signal), so under A46 no lead can count, and none is found.
The winner is again five "Unknown" indicators (0.86 and 0.51 bits per reading, null 0): the outcome leaking through
missingness, not a material effect.

**Reading.** canopy_ring is the one term that survives every pass (6 m and real heights; M5 and U1b; old and fixed
null): houses with more canopy 30 to 100 m away were lost more than the model says. Real heights matter only through
shelter and the gap terms, and only on top of U1b. DINS materials remain unreadable with these rows. Next: A47
greenness terms (pre-fire NDMI, NDVI anomaly, curing) on the same house tables.

## A51 LF1b sandbox (6 Dec 2026, FireSim sandbox/REPORT.md): FAIL on rule 1

Embers that cannot light green cells (p 0) cut LF-S1's outside/strip ratio from 0.52-0.63 (LF1 alone) to 0.31-0.35,
against the 0.25 rule; head and bit-identity pass. Nothing burns beyond 300 m of the strip: the spot fires are gone and
the remainder is sideways creep into green GR2 (herb 120 %) under the wind's cross component. p 0.1: 0.39-0.51. Not
passed, so LF1b enters M6 only if the A50 screen shows a greenness lead strong enough to justify a new sandbox rule
written before a run.

## A52 step 0: cycle-1 triage, how much of the size error is the reference outline (6 Dec 2026)

Exploration on DEV outputs only: A34's M4 per-outline ratios (M5's spread is M4's) for the four calibration fires and
A38's M5 window outlines for the five spent blind fires; 66 outlines. No fire run, no model change, no A42 data.
Code `physics/fire_a52.py`, result `physics/fire/a52_outline_qa.json`, terms REF_A52, chart project files
`wildfire/40_a52_outline_time_check.png`.

- **The scored outline was mis-timed on 4 of 5 spent blind fires.** Outlines sharing a time stamp (within 0.05 h) with
  an outline more than 10 % different in area, or smaller than an earlier one, are flagged: Palisades 33 of 34 (all
  stamped 20.0 h, 11.8 to 96 km²), Lahaina 9 of 9, Smokehouse Creek 5 of 5, Eaton 4 of 5, Almeda 0 of 2. The A38 scorer
  read the last outline at the window's last stamp, so the area ratio it reported is one draw from a wide range:
  Palisades 0.33 (range 0.33 to 2.68), Eaton 3.17 (1.85 to 3.23), Smokehouse Creek 0.11 (0.08 to 0.20), Lahaina 0.51
  (0.29 to 0.51). Calibration fires: Camp 1 of 4 flagged (GeoMAC 3.35 h larger than FEDS 6.95 h); Marshall, Tubbs and
  East Troublesome clean.
- Search (Gaussian two-part code, fire offsets in, y = ln model/mapped area, all 66 rows): dup_stamp saves 1.6 bits
  (b −0.46), non_mono 1.6 (b +0.45), ln_hours 1.0 (b +0.44). Planted (fitted dup_stamp effect removed, +0.8 planted) named, refit
  0.80, 9.8 bits; noise twin (dup_stamp shuffled within fire, 19 times) never as
  good. So the flags carry real error: mis-timed outlines move the score by a factor of about 1.6 either way.
- **Growth-rate lead, on usable outlines only (14 rows, 7 fires):** ln_hours saves 20.8 bits, b +0.64: the model's
  area relative to the map grows like t^0.64 over the first two days. Per fire with two or more usable outlines:
  Almeda +0.72, Camp +0.76, East Troublesome +0.26, Tubbs −0.75 (Tubbs has only a 35 to 43 h window). So 3 of 4 rise.
  Early under-reach and later over-reach are both in one fire (Camp 0.35 at 3.4 h, 1.35 at 20 h), which a single
  outline per fire cannot see. Too few fires for a lead by A45's rule (needs 5 of 7); it goes to research for cycle 2.
- Reading: part of the "too big both ways" pattern on Eaton and Palisades is the reference, not the model. Eaton is
  still too big at its one usable outline (1.85 at 4.3 h) and at CAL FIRE's 24 h figure (2.2, A45); Palisades is 1.39
  at 11.5 h and 0.91 at CAL FIRE's 25 h figure. A52 section 5 (R-QA) fixes the scorer for the TEST look.
- Limits: 66 rows, 9 fires, rows within a fire share model runs; the 10 % tolerance and the 0.05 h window are my
  choices; WFIGS daily perimeters copy the ODA time field, so they are not independent of it.

## A48: pre-fire greenness against M5's errors, per cell and per house (6 Dec 2026)

Exploration on saved runs; no fire run, no model change. Readings: FireSim `scripts/a48_green_tables.py` from A47's
Landsat 8/9 rasters (runs/a48_cells, runs/a48_houses; town, water, snow and gap cells carry no reading and are marked
`g_none`). Search: `physics/fire_a48.py`, results `results/a48/cells.json`, `results/a48/houses.json`, logs
`results/a48_*.log`. The null (readings shuffled within fire) saved 0.000 bits on every search.

**Cells, over side** (burned in the model, not in the record). Checks pass (planted curing on Camp, refit 0.82).
Winner ndmi_anom (−), ndvi_anom (−), curing (+), dline_global (−), dline_type (+); 0.016 bits per reading.
**Lead: dline_global (−)**, lowers held-out bits on 5/7, keeps sign on 5/7: cells below the 20 % curing line (green
herb) are over-burned, which is what treating every herb as cured predicts. dline_type is not a lead (4/7, 4/7), so
one global line is kept (A48 rule). Shrub and timber have no per-type line yet (no LFMC reading; LF2).

**Cells, miss side** (burned in the record, not in the model). Checks pass (planted ndmi_anom on Marshall, 0.82).
Winner ndmi_anom (−), g_none (+); 0.070 bits per reading. **Lead: g_none (+)**, 6/7 lower, 7/7 sign: missed cells
are often cells with no greenness reading (town, mostly). That is a label of where M5 misses, not a greenness effect;
ndmi_anom is named but not a lead (5/7 lower, 3/7 sign).

**Houses, M5 offset.** Checks pass (planted ring_ndmi_anom on Eaton, 0.80). Winner ring_curing, ring_rg,
ring_dline_global, ring_dline_type, g_none; 0.024 bits per reading. **Leads: ring_ndmi_anom (−) 5/7 lower, 5/7 sign;
ring_ndvi_anom (−) 5/7, 6/7**: houses whose ground 30 to 100 m away was browner than its five-year normal were lost
more than M5 says.

**Houses, U1b offset.** Checks pass (0.80). Winner ring_ndvi_anom, ring_curing, ring_rg, ring_dline_global, g_none;
0.019 bits. **No lead**: ring_ndmi_anom drops to 4/7 lower (6/7 sign), ring_ndvi_anom to 2/7 sign. U1b's urban
fuel absorbs what the anomalies carried on M5.

**Predictions (fixed in A48 before any reading).** Over side ndmi_anom lead with b > 0: wrong (b < 0, not a lead;
the lead is the curing line). Miss side no lead: wrong in form (g_none leads, a missingness label). Houses no lead on
either offset: wrong on M5, right on U1b. dline_type not better than dline_global: right.

**Reading.** The one greenness signal on cells is the cured line: M5 over-burns green herb. It goes to step 2 as one
switch (curing below 0.20 slows herb spread, CSIRO grassland curing function) with sandbox cases written first. On
houses the anomaly leads vanish on U1b, so they do not go forward alone.

## A50: batch screen of missing variables, per cell and per house (6 Dec 2026)

Exploration on saved runs; no fire run, no model change. Readings: FireSim `scripts/a50_screen_tables.py` (runs/a50_cells,
runs/a50_houses) and `scripts/a50_history.py` (burn history: MTBS perimeters and USFS FACTS hazardous fuel treatments,
dated strictly before ignition and within 10 years; East Troublesome's window ends on its 14 Oct start). Search:
`physics/fire_a50.py`, results `results/a50/cells.json` (with burn history; `cells_nohistory.json` is the run before
it), `results/a50/houses_off_m5.json`, `houses_off_u1b.json`, logs `results/a50_*.log`. Null saved 0.000 bits on every
search.

**Cells, over side.** Checks pass (planted gust_factor on Camp, refit 0.81). Winner gust_factor (−), wind_bias (−),
aspect_sw (−), road_dist (+), burned_10y (+15, carried by Camp alone); **no lead**. burned_10y varies on 2 of 7 fires'
sampled cells (Camp over, Palisades miss), treated_10y on 2 (East Troublesome, Camp, under 2 % of cells), so neither
can meet 5 of 7. sun_inc is 0 on every Eaton row (night).

**Cells, miss side.** The planted check fails (aspect_sw on Marshall: pooled winner empty, refit 0.84), so under A50 no
lead can count; the winner is the same four wind and terrain terms plus burned_10y.

**Houses, both offsets.** Checks pass (planted veg15 on Eaton, 0.79 and 0.80; noise twin names nothing). Winner
aspect_sw, road_dist, veg15, cc15, occ_none (0.058 bits per reading on M5, 0.046 on U1b).
**Leads on both offsets: cc15 (+), 7/7 lower, 5/7 sign; occ_none (+), 6/7 and 5/7 on M5, 5/7 and 6/7 on U1b.**
- cc15: tree canopy within 15 m of the outline raises loss beyond either model. Same direction as A46's canopy_ring
  (30 to 100 m), which was not in this library; whether cc15 is a separate effect or the same canopy signal nearer the
  wall is not answered here. veg15 (burnable surface fuel share) takes the opposite sign beside it (−, 2/7 sign on U1b).
- occ_none: houses with no FEMA USA Structures point within 10 m are lost more. That marks a data gap (outbuildings,
  new builds, offset points), not a material: a label, not a cause.
- nonres and ln_area are not leads (boot 0.0 to 0.4).

**Predictions (fixed in A50 before any reading).** wind_bias over-side lead with b > 0: wrong (b < 0, not a lead).
gust_factor not a lead: right. aspect_sw miss-side lead: not testable (check failed); road_dist not a lead: right.
burned_10y over-side lead: wrong (too few cells). veg15 house lead: wrong; the lead is canopy (cc15), not surface fuel.
nonres and ln_area not leads: right.

**Reading.** Nothing on the wind, terrain, road or burn-history side survives. On houses, close canopy does, on both
offsets, joining canopy_ring as the steadiest house signal in A46 to A50. Step 2 candidate switches so far: the curing
line on herb (A48) and canopy near the house (cc15 with canopy_ring, as one ember/flame-contact term from a published
form, sandbox first). occ_none goes into reports as a label only.

## A52 rehearsal: M6 against M5 on three DEV fires, stop rule holds (7 Dec 2026)

Fire cycle 1, stage 3, scored exactly as PROTOCOL-FIRE A52 sections 3 and 5 and A52d say. Exploration on DEV fires
(Marshall, East Troublesome, Almeda); no new fire run. Runs: FireSim `results/a52_rehearsal/run.sh` (60 of 60 seed runs
with result.json, no failed tries; M6 = M5 + F1 TG1 + F2 curing + F3 CR1, 8 seeds; each fix off at seeds 0-3). F5 (CC15)
is not in M6 because CC-S1 failed (FireSim 3f45c59); F6 is empty (A52c). Scorer FireSim `scripts/a52_score.py`, table and
chart `scripts/a52_report.py`; outputs `results/a52_rehearsal/score.json`, `TABLE.md`, `a52_rehearsal.png`.
Self-check: the scorer reproduces A41's stored M5 numbers exactly on all three fires (n, destroyed, house bits, own-rate
bits, AUC, expected lost). R-QA: every in-window outline of the three fires is usable (2, 3 and 2 outlines).

**Verdict: STOP. No TEST look (A42 look 1 is not spent).** All three stop tests hold:

| stop test | M5 | M6 (8 seeds) | threshold | holds |
|---|---|---|---|---|
| pooled house bits per building, population B (34,818 buildings) | 0.5927 | 0.6327 | M6 > M5 | yes |
| median over fires of mean usable-outline Jaccard | 0.376 | 0.231 | falls > 0.01 | yes |
| mean abs ln area ratio, Marshall | 0.183 | 0.353 | grows > 0.223 | no (+0.170) |
| mean abs ln area ratio, East Troublesome | 0.819 | 1.382 | grows > 0.223 | yes (+0.563) |
| mean abs ln area ratio, Almeda | 0.615 | 0.872 | grows > 0.223 | yes (+0.257) |

Per fire, house bits (M5 S1 / M6 with the A52d rule S2), Jaccard and area ratio (model/observed):
- Marshall: houses 0.280 / 0.466 (own rate 0.417), AUC 0.879 / 0.457; Jaccard 0.460 / 0.439; area 0.83 / 0.70.
- East Troublesome: houses 0.808 / 0.564 (own rate 0.498), expected lost 73 / 246 of 618; Jaccard 0.376 / 0.231;
  area 0.44 / 0.25.
- Almeda: houses 0.808 / 0.817 (own rate 0.635); Jaccard 0.022 / 0.020; area 1.85 / 0.56.

**Drop rule (removal vs M6 seeds 0-3, S2 rule reading; F4 vs M6 8 seeds):**
| fix | house bits better when removed | median Jaccard better when removed | verdict |
|---|---|---|---|
| F1 TG1 | −0.0295 | 0.0000 | keep |
| F2 curing | −0.0121 | **+0.151** | **drop** |
| F3 CR1 | −0.0247 | +0.0001 | keep |
| F4 S2 (S1 in its place) | **+0.0060** | 0 | **drop** |

**What drives the stop.**
- Spread: F2 curing alone. With curing off, East Troublesome goes back to Jaccard 0.382 and area 0.45 (M5 0.376, 0.44)
  and Marshall to 0.145 abs ln area (better than M5). Curing shrinks East Troublesome (timber, already under) to a
  quarter of the map and turns Almeda's overshoot (1.85) into an undershoot (0.56). A48's over-side curing lead did
  not carry over into whole-fire spread on these three fires.
- Houses: the rule-reading S2. Leave-one-fire-out on two fires gives unstable fits: scoring Marshall it is fitted on
  East Troublesome + Almeda and comes out (a −2.11, b 0.001, c +0.93): no weight on the lit share and loss rising
  away from wildland (Almeda's town pattern), so Marshall's AUC falls from 0.879 to 0.457 and its expected loss doubles
  (2,231 vs 1,196 recorded). With S1 in its place M6 is still worse than M5 (0.627 vs 0.593), because S1's share was fitted
  on M5's lit shares, and M6 lights fewer of Marshall's lost houses (expected 910 of 1,196).
- Nulls and failures stated plainly: no fix improved median Jaccard; no M6 variant beats M5 on pooled house bits under
  the rule reading; Almeda's Jaccard stays near 0.02 in every variant (its all-or-nothing ignition, out of cycle 1).

**A52d second reading (reported, decides nothing).** S2 fitted on M5 lit shares of the other DEV fires with a damage
record (up to six) and applied to M6: pooled 0.5404, below M5's 0.5927, and below the rule reading on all three fires
(Marshall 0.382, East Troublesome 0.511, Almeda 0.702). The fit is stable across held-out fires (b 0.16 to 0.20, c −0.81
to −1.20: loss falls with distance from wildland). By A52d the frozen S2 would therefore be the second reading's pooled
seven-fire fit (a −0.877, b 0.190, c −0.892); moot while the stop rule holds. Under this reading every M6 variant scores
0.540 to 0.545 pooled, so the house side of the stop comes from the rule reading's two-fire fits, not from TG1 or CR1.

**Reading sensitivity of the keeps (reported, the rule stands as written).** Under S1 instead of the rule S2, removing CR1
improves pooled house bits by 0.008 (it would be dropped) and removing TG1 worsens them by 0.006 (kept). TG1 is kept
under both readings; CR1's keep depends on the S2 reading.

**Compressor on M6's errors (A45 cell search, three fires only; `physics/fire/a52_a45_m{5,6}_3fires.json`, tables
FireSim `runs/a52_cells_m6` built by `scripts/a52_compressor_tables.py`).** `fire_a45.py` takes `--fires` for this; with
three fires the 5-of-7 lead rule cannot be met, so only "named" terms are read. Over side: the planted check fails on both
M5 and M6 at three fires, so nothing there counts. Miss side (checks pass): M5 names fuel_grass, fuel_timber, rh_window,
ign_distance; M6 names the same plus fuel_shrub. **The miss list did not shrink**: missed area at the A45 outline (seed
mean P ≥ 0.5) Marshall 9.3 → 10.3 km², East Troublesome 422 → 574 km², Almeda unchanged (23.1, every mapped cell
missed); over-burned area fell (Marshall 4.0 → 2.6, East Troublesome 50.8 → 18.5 km²). M6 trades over-burn for more
miss. House tables with M6 offsets are written (`runs/a52_houses`, off_m5 self-check 1.0 on all three fires); the A46
house search on them was not rerun here.

**Next (for the cycle-1 owner, not decided here).** By A52 section 3 the TEST look does not happen with this M6. The
ablation rule drops F2 and F4 (rule reading); a candidate of M5 + TG1 + CR1 with S1 or with the A52d second-reading S2
has not been run as a whole and is not scored here.

## A54: cycle-2 triage reads on saved M5 runs (8 Dec 2026)

DEV fires only, saved M5 8-seed runs, no fire run, no A42 data. FireSim `scripts/a54_reads.py` (3e74e8a), results
`results/a54/read2_s2.json`, `read4_growth.json` and logs. Read 3b (TCC yard trees) waits for the owner's word on the
download and is reported below when run.

**Read 2, S2 on all DEV fires: not a lead.** Population B rows of the seven fires with an open damage record (Marshall,
East Troublesome, Tubbs, Camp, Almeda, Eaton, Palisades; Lahaina and Smokehouse Creek have none). Leave-one-fire-out,
each fire's houses weighted equally; S1's s refitted on the same training folds (0.33 to 0.64; 0.45 typical).
| held-out fire | a | b | c | S2 bits | S1 bits | own-rate bits | S2 AUC | S1 AUC |
|---|---|---|---|---|---|---|---|---|
| Marshall | -0.845 | 0.159 | -0.810 | 0.380 | **0.283** | 0.417 | 0.888 | 0.879 |
| East Troublesome | -0.800 | 0.175 | -0.973 | **0.509** | 0.804 | 0.498 | 0.589 | 0.530 |
| Tubbs | -0.822 | 0.176 | -0.927 | 0.544 | **0.522** | 0.629 | 0.783 | 0.811 |
| Camp | -1.562 | 0.137 | -0.100 | **1.402** | 1.564 | 0.993 | 0.768 | 0.766 |
| Almeda | -0.758 | 0.200 | -1.196 | **0.710** | 0.814 | 0.635 | 0.354 | 0.428 |
| Eaton | -0.739 | 0.300 | -0.350 | **1.093** | 1.268 | 0.595 | 0.488 | 0.413 |
| Palisades | -0.721 | 0.210 | -1.652 | **0.935** | 1.069 | 0.793 | 0.515 | 0.621 |
- (i) S2 beats S1 on 5 of 7 (needs 5): holds. (iii) c < 0 in every fold: holds. (ii) RG-CAL1 fails: S2's AUC is 0.074
  below S1's on Almeda and 0.106 below on Palisades (the distance term ranks those houses worse than lit share alone).
- Learning curve, c: 3 fires (35 subsets) median -0.55, range -3.31 to +0.78; 5 fires (21) median -0.79, -2.43 to
  +0.38; all 7: -0.892 (pooled theta -0.877, 0.190, -0.892, as A52d's second reading). c only settles near -0.8 with
  five or more fires; with three it can take either sign.
- Where S2 wins, it mostly wins by moving the expected count toward the base rate (East Troublesome expected 947 vs
  S1's 47, 618 recorded), not by ranking: on four of seven fires both readings rank no better than a coin (AUC < 0.62).
  **The house calibration stays S1 for cycle 2.**

**Read 4, growth rate: not a lead.** Every R-QA-usable outline inside each fire's saved run (calibration fires: the
run's hours; blind fires: 72 h), y = ln(M5 8-seed median area / mapped area), x = ln(hours).
- Usable outlines: Marshall 1, East Troublesome 3, Tubbs 3, Camp 3, Almeda 2, Eaton 1, Palisades 1, Lahaina 0,
  Smokehouse Creek 0. R-QA removes most of the blind fires' operational outlines (same time stamp, areas 10 % apart:
  Palisades keeps 1 of 34, Eaton 1 of 5, Lahaina and Smokehouse Creek none).
- Per-fire slopes: East Troublesome +0.27, Camp +0.72, Tubbs -0.77, Almeda -0.28 (Almeda's median seed barely spreads,
  A52's all-or-nothing ignition, so its ratios are near 0). Pooled slope with fire intercepts **+0.32, fire-cluster
  bootstrap SE 0.32** (2,000 resamples): not beyond 2 SE; same sign on 2 of 4 fires (needs 3).
- Step 0's ~t^0.64 (3 of 4 fires) used the seed-mean area and A34/A38's outline sets; with the median and R-QA's
  stricter outline set, too few fires carry two usable outlines for a growth slope to be read. Not a lead; the
  cycle-2 research note stays open, now with "more usable outlines" as its first need.

**Predictions (A54, before the reads).** Read 2 a lead with c < 0 in every fold: the sign held, the lead did not
(RG-CAL1). Read 4 a lead with a positive slope: the sign held pooled, the lead did not.

## A54 read 3b: yard trees from USFS Tree Canopy Cover (8 Dec 2026)

Read on the owner's yes (8 Dec, 12:08Z). Source: USFS Percent Tree Canopy, Science version, CONUS v2025-6, the year
before each fire (2016, 2017, 2019, 2020, 2024), window-read from the published zips to each fire box (17 MB of clips
kept, `data/<fire>/tcc/`; nothing else stored). Readings: FireSim `scripts/a54_tcc.py` (fd70517) on the A50 house
tables: mean TCC over FBFM 91 (town) cells 0-15 m (tcc15) and 15-30 m (tcc30) from the footprint edge and 30-100 m
from the house (tcc100); a ring with no town cell takes the fire's median and tcc_none = 1 (share 2 % Eaton to 76 %
East Troublesome, 47 % Camp). Search: `physics/fire_a54.py`, A46's on the M5 offset, all seven fires, planted tcc15 on
Eaton, readings null; `results/a54/houses_tcc.json`, `houses_tcc_cc.json`.

**TCC alone.** Checks pass (planted refit 0.80; noise twin names nothing; null saves 0.000). Winner tcc100 (+),
tcc_none (−); 0.011 bits per reading. **No lead.** tcc15: lowers held-out bits on 3 of 7, sign on 4 of 7 (+ on
Marshall, Tubbs, Camp, Eaton; − on Almeda, Palisades, East Troublesome). tcc30 4/7, 4/7; tcc100 3/7, 5/7.

**TCC with cc15.** Checks pass. Winner tcc15 (−), tcc100 (+), tcc_none (−), cc15 (+); 0.020 bits per reading.
**Lead: cc15 only (7/7 lower, 5/7 sign, bootstrap 1.0), as in A50.** TCC on town cells does not absorb it; the two
correlate weakly (r 0.20 to 0.33 per fire).

**Reading.** The canopy signal near lost houses is LANDFIRE canopy on any cell within 15 m (mostly wildland and
treed cells at the town edge), not tree cover on town cells. A52's CC-S1 note guessed that the cc15 lead was yard trees
LANDFIRE maps as town; TCC says it is not. Predictions (A54): read 3b a lead with b > 0 that absorbs most of cc15:
wrong on both. Cycle 2 keeps cc15 as the house canopy reading; a yard-tree fuel map is not supported by this read.

## A55 rehearsal: M6c against M5 on three DEV fires, stop rule holds on house bits (8 Dec 2026)

Fire cycle 2, scored by the A52 section 3 rules as A55 and its addendum set them (M6c = M5 + F1 TG1 + F3 CR1 + F4b; F2
curing, F5b and cc15 out). Exploration on DEV fires (Marshall, East Troublesome, Almeda). Runs: FireSim
`results/a55_rehearsal/run.sh` (M6c 8 seeds; TG1 off and CR1 off at seeds 0-3; 48 of 48 seed runs). M6c seeds 0-3 are A52's
M6noF2 runs, bit-identical on the smoke seed (Marshall seed 0) and copied in with a provenance file. A power cut stopped the chain
on Almeda noCR1 seed 1; every finished output was checked (result.json parses, no Traceback, all 324 npz load) and the chain
reran only that seed onward. Scorer FireSim `scripts/a55_score.py`, table `scripts/a55_report.py`; outputs
`results/a55_rehearsal/score.json`, `TABLE.md`, `NOTES.md` (FireSim 616021d).

F4b: s = 0.459 (fit_s1 on the saved M5 lit shares of all seven DEV fires, each fire weighted equally; S1 is 0.7121).
Leave-one-fire-out s: 0.452 / 0.459 / 0.450.

**Verdict: STOP. No A42 look (look 1 is not spent).** One stop test holds:

| stop test | M5 (S1) | M6c (F4b, 8 seeds) | threshold | holds |
|---|---|---|---|---|
| pooled house bits per building, population B (34,818 buildings) | 0.5927 | 0.6018 | M6c > M5 | yes |
| median over fires of mean usable-outline Jaccard | 0.376 | 0.382 | falls > 0.01 | no |
| mean abs ln area ratio, Marshall | 0.183 | 0.148 | grows > 0.223 | no |
| mean abs ln area ratio, East Troublesome | 0.819 | 0.806 | grows > 0.223 | no |
| mean abs ln area ratio, Almeda | 0.615 | 0.687 | grows > 0.223 | no |

Drop rule: TG1 removed improves house bits by +0.0130 (Jaccard +0.0015), **drop**; CR1 removed +0.0259 (Jaccard -0.0014),
**drop**; F4b removed (M6c with S1) +0.0040, keep (under 0.005). Regression cases all pass: RG-ET1 area ratio 0.44 -> 0.45
(x1.014), RG-ALM1 1.85 -> 1.99 (x1.075), RG-CAL1 AUC Marshall 0.879 -> 0.875, East Troublesome 0.530 -> 0.546, Almeda
0.428 -> 0.411.

Per fire (M5 S1 / M6c F4b): house bits Marshall 0.280 / 0.286, East Troublesome 0.808 / 0.795, Almeda 0.808 / 0.829;
Jaccard 0.460 / 0.451, 0.376 / 0.382, 0.022 / 0.019; area ratio 0.83 / 0.86, 0.44 / 0.45, 1.85 / 1.99.

Readings (not rules):
- With curing out, the spread harm of A52 is gone: TG1 and CR1 barely move burned area. The loss is on houses.
- M6c is worse than M5 even with S1 (0.5978), so the loss is not F4b's alone.
- F4b's one s does not carry to these fires: on M5's own runs F4b is already worse than S1 (0.5953). Marshall's expected loss
  is 1239 at S1 against 1196 recorded, 798 at F4b. The pooled s is set by the other four DEV fires.
- Seed count (4 against 8: 0.6309 against 0.6018) moves house bits more than any fix; ablations are paired 4 against 4.
- Almeda's house AUC is below 0.5 in every variant (0.41-0.45). No cycle-2 fix touches the inverted ranking there.

## A58b: the A45 lead rule passes pure noise (10 Dec 2026)

Dry run of physics/fire_ag1.py (the A45 search with AG1_CELL) on made-up over-side tables: 7 fires, 1,500 rows each, y drawn at 0.3 independent of every reading. Planted check and noise twin both passed, and the pooled winner was empty. Yet the A45 lead rule (a term alone lowers held-out bits on >= 5 of 7 fires and keeps its sign on >= 5 of 7) marked 3 of 12 terms as leads: curing, ag_green and path_ag. Under no effect, each fire's sign is a coin flip, so same sign on 5 or more of 7 happens about 45 % of the time. A held-out "lower" can be a sliver. From A58 on, a fire lead also needs the term to be named (pooled winner, bootstrap >= 0.5, bits above the null maximum), plus the tiled check (Protocol 38). Leads from A45, A46, A48 and A50 that were counted under the old rule should be re-read for "named" before they steer a build: canopy_ring (A46), g_none (A48 miss side) and the curing line (A48 over side). cc15 (A50) was also named, and its recheck is the same.

## A57b corridor search and A58 AG1 search: no lead (run 10 Dec, pushed FireSim 68018ec)

- **A57b (within fire, HRRR fixed):** valid. The planted check named stream_near; the noise twin named no corridor term (contrast only). The pooled winner is contrast plus valley_floor and **does not transfer** across leave-one-fire-out folds. valley_floor has the same sign on 7 of 7 fires, but that sign is negative: valley-floor cells lose less than modelled, the opposite of the Almeda corridor idea. Almeda alone names nothing. **No corridor lead.** The prediction (a corridor term named pooled, not transferring) was right in form, wrong in which term.
- **A58 AG1:** **invalid.** The planted ag_green check failed to recover the effect. Green farmland is only 2.3 % of Almeda's sampled over-side cells, and Marshall and East Troublesome have none. So no read either way, under the A58 rules.
- The compressor thread's AG1 forecast (gridzip 8277a3d, written before any FL9 run) is about 8 % less burned area on Almeda's escaped seeds (range 3-25 %), with under a 5 % chance of changing the verdict. AG1 is weak for Almeda. The FL9 switch's off-check passes (bit-identical).
- Next: the reference check (WFIGS origin versus scoring outline) and the over-burn by hour band and head/flank/back reads (fire-fast-loop/ALMEDA-OVERSPREAD-NOTES.md). The real fire's length-to-breadth ratio is about 30 or more, against FireSim's ellipse cap of 8 (about 4 at Almeda's winds).

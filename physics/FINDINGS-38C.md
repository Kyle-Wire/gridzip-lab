# Findings 38: what the compressor's track record says, and seven upgrades that close the gaps

_File named 38C (compressor) because the heat thread's Protocol 38 took the plain number on its own branch the same day._

10 Dec 2026. Protocol: `PROTOCOL-38C.md` (pushed before scoring; amendments A1 to A5 dated there).
Code: `physlib/causal.py`, `physics/sweep38/`. Results: `results/physics/sweep38/`. Charts: `physics/figures/p38_*.png`.
CPU only, spent DEV data only. Follows Findings 37.

## One-line answer

The compressor has been good at saying "nothing here" (3 of 3 held up) and at finding bugs with one clear
mechanism (5 fixes worked), and poor at turning a ranked signal into a fix that pays (8 did not). The reason is
the same every time: it reported how well an input *ranks* with the error, never how much error a fix would
*remove*, nor whether the input is a cause or only travels with one. It now reports both, plus a probability,
and grades each lead. On today's 13 tables only one lead gets an A (wind, near walls), and that is the one lead
family with a fix that worked.

## Part A: track record (`sweep38/leads.json`, chart `p38_track_record.png`)

19 leads since 22 Nov that a model thread acted on: **5 fixes worked, 8 did not, 3 "nothing here" calls held up,
3 not scored yet.** (Updated 10 Dec 10:20 AM ET: the heat thread's Protocols 38 to 40 showed the per-sensor sun response is about 6 %, not 44 %, of sensor spread and does not follow shade; counted as a miss.)

- Worked: heat timing (1 h late), flood grate on grade, ground reference, wind near-wall refinement, hurricane
  start offset. Each had one mechanism and a large effect, or was a plain bug.
- Did not: river bed carve G1 (0.061 m against a 0.10 m bar), carve on top of G3, bridge scour, fire town fuel,
  fire canopy ring, fire curing, fire block density (the Protocol 37 lead, scored this morning: no transfer).
- What the misses share: rank is not size; a marker is not a cause; inputs built from the measurement; p read
  as probability; fix results never fed back in.

## Part B: upgrades, each tested on planted data (chart `p38_upgrades.png`)

| | Upgrade | Finds planted | False on noise | Verdict |
|---|---|---|---|---|
| V1 | Expected gain: drop in typical miss if the term were fixed, groups left out, 80 % range, optional physical cap | range covers the true gain 100 % (bar 70 %) | n/a | KEPT (ranges are wide) |
| V2 | Bayesian inclusion probability (random-intercept model averaging) | 72.5 % at 0.8 (bar 70 %) | 5 % | KEPT at 0.8. Missed twice at 0.5 (first: power 28 %; after refitting group variance per model: false 14.5 %). The 0.8 line was picked on one set of seeds and confirmed on another. |
| V3 | Cause graph: which inputs stay when others are held fixed | true cause kept 100 %, its noisy copy kept 2.5 % | 5.5 % | KEPT |
| V3 | Leak guard: inputs built from the measurement | 100 % | 0 % | KEPT as a prompt; wrongly flags a copy of the model output 23 % |
| V4 | Tree importance and effect curves | 55 % (bar 90 %) | 3 % | DROPPED. First try 90 % false; with a chance guard, power fell. Left off charts. |
| V5 | Too flat / too stretched with measurement scatter allowed for | 100 % | 6.5 % (old check 18 to 22 %) | KEPT (first try 14 % false; range widened, new seeds) |
| V6 | Weakest link a table can find | formula within 0.02 of simulation | n/a | KEPT |
| V7 | Experiment read: paired before/after at the same sites | 98 % | 5 % | KEPT |

## Part C: checking the new tools against what already happened

- **The bed carve G1, looking back.** From the pre-fix table alone, with the physical limit that a carve can
  lower the water by at most the depth it adds, V1 forecasts a gain of 0.071 m (80 % range 0.00 to 0.27) at the
  four probe gauges and a 47 % chance of reaching the 0.10 m bar. Measured: 0.061 m. The straight-line forecast
  without the limit is useless there (-0.33, range -0.86 to 0.21) but still contains it. One case, spent data.
- **The grade, looking back.** Three leads can be regraded from their tables: river bed deficit B (fails "built
  from the measurement" and "worth it") and its fix missed; fire block density B (explained away by buildings
  within 100 m and grass on the path; forecast gain negative) and its fix missed; wind near wall A and its fix
  worked. Three cases is an anecdote, not a validation.
- **The kept river fix G3, read as an experiment.** G3 (channel roughness) helped most where the bed is most
  wrong: rank correlation +0.76 with the surveyed bed deficit, p 0.014, 10 gauges (family-wide p 0.08). The
  dropped carve-on-top G13 shows the same pattern (+0.86, p 0.011, 8 gauges). Reading: G3 is partly standing in
  for missing riverbed, so its roughness value and any bed fix should be tuned together, not one after the other.
- **On record before the result: the bed-survey probe G36** (MN, NH, NY plus PA control, running today).
  Forecast gain in typical miss, from G3 errors and the surveyed deficit: full carve (K = 1.0) 0.08 m, 25 %
  chance of reaching 0.10 m; best near K = 0.4 at 0.52 m (80 % range 0.14 to 1.06). A full carve overshoots at
  New York. This will be scored against the probe.

## Part D: all 13 tables regraded (chart `p38_dashboard.png`, one page each `p38_<table>.png`)

| Table | Top lead | Grade | Fails | A perfect straight-line fix buys | Note |
|---|---|---|---|---|---|
| Flood river, before fix | bed deficit | B | built from measurement; worth it | 13 % (range crosses zero) | hidden bed is the same thing (explained away) |
| Flood river, after G3 | bed deficit | C | too few gauges to test | 43 % (0.05 to 1.1 ft) | 10 gauges can only see rho 0.86 or more |
| Flood walls | none | | no inputs stored | | gap |
| Flood tidal | onset level | C | built from measurement; worth it; groups | 10 %, range crosses zero | |
| Flood surge (gauge baseline) | open ocean | B | not direct; worth it | nothing | mark uncertainty and tidal river are "likely real" (0.99, 0.98); baseline is too flat even after allowing for mark scatter |
| Flood sea level | sea level wobble | B | not direct; worth it | 2 % | |
| Wind street | near wall | **A** | none | 13 % (1.2 to 5 points of 26) | cells-to-wall and side wall are explained by near wall and lee wall; lee wall stays as a second cause |
| Heat air | sun over wind | B | worth it | nothing as a straight line | sun, soil moisture, mixing depth likely real (1.0); model too flat |
| Fire spread | distance from start | B | worth it; 4 fires | range crosses zero | wind at 10 m is explained by calm hours and wind run |
| Fire houses | houses in block | B | not direct; worth it | negative | explained by buildings within 100 m and path grass |
| Ground | signed ring | C | built from InSAR itself; worth it; groups | 7 %, range crosses zero | |
| Hurricane, ahead/behind | model turn | B | not direct; worth it | 0 % | |
| Hurricane, left/right | jet wind at 200 hPa | B | worth it | 0 % | jet wind, last-run error, northwest drift likely real (1.0, 1.0, 0.95) but together move the miss by under 1 mi |

The pattern across models: links are real, sizes are small. Outside wind and the river bed, no single
straight-line term is worth 10 % of the typical miss. That matches the track record better than the old p
values did, and it says where not to spend GPU.

## What changes in how the compressor is used

1. A lead goes to a model thread with its grade, its forecast gain against that thread's pass bar, and whether
   it is direct. "Named, p 0.03" alone is no longer a reason to build.
2. Inputs built from the measurement are tagged in the table builder and can never carry an A.
3. After every probe, run `causal.delta_screen` on the before/after errors. Experiments outrank patterns.
4. Before a probe, write the `gain_forecast` down. The G1 retro and the G36 forecast are the first two entries
   of that calibration record; it needs about ten before the forecast ranges can be trusted or tightened.
5. Tables that cannot see rho 0.7 (river after G3, sea level, ground, fire spread between fires) need more
   sites, not more terms.

## Still open

- V2 has no power between 0.5 and 0.8 worth naming, and splits probability between twin inputs by design.
- V4 failed: there is still no trustworthy read of *which* input carries a curved effect (river: 27 % as lines,
  72 % in any shape).
- The Protocol 37 engine null (U1c) still has only 52 % power. V2 is the better "is it real" read where there
  are 12 or more groups.
- The gain forecast assumes a fix removes a straight-line term. Real fixes change the model and can move other
  errors (curing did). Only the cap mode encodes physics, and only one retro case supports it.
- Grades were designed after reading the misses, so the three-case retro is not independent evidence.

## How to run

```
python -m physlib.test_causal V1 V2 V3 V4 V5 V6 V7      # planted tests (set OMP_NUM_THREADS=1)
python -m physics.sweep38.run [table ...] | experiments
python -m physics.sweep38.figures
```

## Loop cycle 1 (10 Dec afternoon): the curved-effect read (V4b, Amendment A6)

Rule written and pushed before scoring (commit 1771132). `causal.shape_screen` bins each input into equal-count
bins and asks how much of the error's spread sits between bins, between groups and within groups, with the
same group-keeping shuffles as `scan.screen`. No model is fitted.

| planted case (20 groups x 15 rows) | result | bar |
|---|---|---|
| step on a row-level input, ranked first, family p <= 0.05 | 100 % of 40 | 90 % |
| U shape on a row-level input (rank correlation sees it 15 %) | 100 % of 40 | 80 % |
| false finds on clustered noise | 6 % of 100 | <= 10 % |
| not in the rule: step / U on a group-level input | 12.5 % / 7.5 % | |

**Kept.** Limit: with ~20 groups it cannot find a bent effect that differs only between groups (5 bins of 4
groups). `gain_forecast(..., bins=5)` gives the held-out gain of a bent (binned) fix.

What it found on the 13 tables (`results/physics/sweep38/<table>.json` keys `shape`, `gain_bins`;
chart `physics/figures/p38_bent_effects.png`):

| table | input | shape | straight-line check | bent fix buys (line) |
|---|---|---|---|---|
| wind street | cells to wall | step: -51 % within ~2.4 cells, +7 to +12 % beyond | saw it | 15 % (5 %) |
| wind street | side wall | too slow at both ends (-17 %, -15 %), too fast between (+9 to +13 %) | saw it, q 0.01 | 11 % (0 %) |
| river (before fix) | bed deficit | only the end bins are off (-3.2 ft, +3.7 ft), middle flat | saw it | 0 % (13 %) |
| river (before fix) | flow / 2-year flood | hump (+0.6 ft at 0.7x, -0.6 ft at 3x) | **missed** (q 0.47) | 0 % |
| fire spread | wind at 33 ft | under-burns below 10 mph, over-burns at 21 mph | saw it | 17 % (12 %) |
| fire spread | path slope | U | **missed** (q 0.51) | 7 % (2 %) |
| hurricane left/right | northwest drift | U, 10 to 18 mi each way | **missed** (q 0.13) | 4 % |
| heat air | mixing depth | warm when shallow, cool when deep | saw it | 0 % |

Reading: (1) wind's near-wall miss is a step at the first ~3 cells, and the side-wall term is bent, which is why
its straight-line gain was nil; together these are the first "bent" leads worth a switch. (2) The river bed
deficit matters only at the extremes, which fits the forecast that a partial carve (K ~ 0.4) beats a full one.
(3) Heat: every bent read still buys nothing city-wide, so the earlier "nothing to buy" verdict holds for curved
fixes too. (4) Fire and heat rows are neighbors in space/time, so their within-group checks are optimistic
(fire has only 4 groups); treat those as shapes to look at, not graded leads. Empty: river after G3, tidal,
sea level, ground, walls.

### Hurricane intensity (the missing table, supplied by the hurricane thread 10 Dec)

Tables I1 (Atlantic 2018-21, 1,433 rows, 73 storms) and I2 (2023-25, 939 rows, 43 storms), DEV only;
`physics/sweep38/hurricane_intensity.py`, `results/physics/sweep38/hurricane_intensity.json`. Bar set by that
thread: gain >= 0.5 kt with the 10th percentile above 0.

- **No non-marker input clears the bar at 24, 48 or 72 h, straight or bent.** Only the NHC-minus-model marker
  does (24 h: 1.5 kt, 1.0 to 2.0).
- Bent shapes that pass the chance check but not the held-out gain: room to grow at 48 h (p 0.004; gain 0.45 kt,
  low end -0.24), start pressure, inner-core cold cloud, IR asymmetry at 72 h (step near 0.5 to 0.6; gain 1.8 kt,
  low end -0.6), model change at 72 h (gain 1.3 kt, low end -0.2). The RI index and minimum IR temperature show
  nothing bent.
- Fast strengtheners (72 h, +45 kt): inner-core cold cloud separates them between storms (rho +0.54, q 0.01).
Grade: C (too few storms for the 72 h shapes). Lesson repeated: a real shape is not a gain.

## Loop cycle 2 (10 Dec afternoon): keeping neighbors together (V8 / V8b, Amendments A7 to A9)

Fault: on tables whose rows are neighbors on a map, the within-group shuffle counts the same evidence many
times. On planted smooth noise (4 groups of 40 x 40 points) the row-level `scan.screen` cried wolf on **100 %**
of seeds. Fix: `causal.blocked` averages rows into map tiles; the tiles are rotated in raster order.

| version | false (screen / bent) | power | verdict |
|---|---|---|---|
| 16 tiles per group, tiles shuffled (A7) | 14 % / 7 % | 82.5 % | missed (false) |
| 16 tiles, rotated (A8, new seeds) | 6 % / 5 % | 62.5 % | missed (power): dropped |
| 36 tiles, rotated (A9 = V8b, unseen seeds, one run) | 5 % / 9 % | 95 % | **kept** |

The 36-tile setting was chosen after seeing the second run, which is why it had to pass on unseen seeds. A
planted step is found by the tiled bent read only 65 % of the time: tiling costs power for bent effects.

Rerun (`physics/sweep38/tiled.py`, `results/physics/sweep38/tiled.json`, chart `p38_neighbors.png`):
- **Fire spread (A32 tables): 16 of 19 inputs passed the old check, 2 survive**: distance from start
  (rho -0.36, family p 0.017) and buildings within 100 m (rho -0.35, p 0.024), both direct. The cycle 1 fire
  shapes (wind speed, path slope) do **not** survive and are withdrawn. Protocol 37's fire-spread signal list
  should be read as these two only.
- **Wind street (6 cases): near wall, cells to wall, lee wall survive; side wall survives as a bent effect only;
  front wall fails.** The grade A lead stands.
- Storm-surge marks: 43 per storm, too few to tile; within-storm results there stay "optimistic".

### Wind thread's new tables (T21, 8 cells/H; `physics/sweep38/wind_t8.py`)

Bounce-back walls vs slip walls + inflow fix, same 105 points, seeds averaged. The near-wall step is gone with
slip walls (nearest bin +0.73 to +0.20 ln; bent p 0.001 to 0.17; 86 of 105 points improved, gain concentrated
near walls, rho +0.44). Left over and untouched by both fixes: lee wall (+0.64 at strong lee; bent fix 20 %) and
side wall as a step (no wall alongside: model too slow by 0.4 to 0.55; wall alongside: too fast by 0.25 to 0.35;
bent fix 23 %, straight line none). One case, so p values are optimistic.

### Track-record note from the fire thread (10 Dec, their FINDINGS-FIRE "A58b")

The older fire lead rule ("lowers held-out bits on >= 5 of 7 fires and keeps its sign on >= 5 of 7") named 3 of
12 terms as leads on pure-noise tables: with no effect, a sign held on 5 or more of 7 happens about 45 % of the
time. Leads counted under that rule alone (canopy ring A46, g_none A48, curing line A48, cc15 A50) were weaker
than recorded; canopy ring and curing are already scored as misses in `sweep38/leads.json`. Fire leads now must
be named by the pooled winner and pass the tiled check (`causal.blocked`). A second, independent case of the
same fault as Protocol 37: a vote count across few groups is not a chance check.

## Loop cycle 3 (10 Dec): the forecast record (`physics/sweep38/calibration.py`, `calibration.json`, chart `p38_forecast_record.png`)

Does `gain_forecast` tell a thread what a fix will buy? Four fixes that already ran, forecast from the table as
it stood before each fix (retro: computed after the fact, disclosed):

| fix | forecast (10-90 %) | measured | |
|---|---|---|---|
| wind slip walls (near-wall term), T21 | 0.224 ln (0.164 to 0.319) | 0.212 | inside |
| wind inflow turbulence (lee term, bent) | 0.053 ln (-0.003 to 0.123) | 0.013 | inside |
| river bed carve G1 (capped) | 0.071 m (0.00 to 0.27) | 0.061 | inside |
| river carve on top of G3, G13 (capped) | 0.285 m (0.075 to 0.455) | -0.032 | **missed** |

3 of 4 inside. The miss used `bed_deficit`, an input built from the measured stage (tagged USES_OBS): after G3
the roughness fix had already absorbed part of what the deficit stood for, and the forecast could not know.
Rule added: no gain forecast is handed over for an input tagged as built from the measurement, and a forecast
made before fix A is void after fix A lands (re-forecast from the new table).

Forward forecasts now on record, written before their runs: G36 full survey carve 0.08 m (-0.32 to 0.39) and
K 0.4 0.52 m (0.14 to 1.06); wind T9 lee fix at most 0.055 ln (-0.004 to 0.098); a wind side-wall switch at
most 0.063 ln (-0.067 to 0.095). The wind numbers are ceilings for a perfect fix on one case.

### Fresh fire tables at M5 (10 Dec, `physics/sweep38/fire_m5.py`, `results/physics/sweep38/fire_m5.json`)

FireSim branch duioh2 `results/error_tables/*_M5.npz`: 16,224 points on 4 usable fires (Camp, East Troublesome,
Marshall, Tubbs), 144 rotated tiles. The model misses 38 % of points and over-burns 21 %. Surviving the tiled
check: **distance from the start** (rho -0.42, family p 0.011; same sign as A32; negative in 3 of 4 fires, flat
at Tubbs) and **developed land along the path** (rho -0.38, p 0.033; was 0.30 at A32), both direct in the cause
graph. Buildings within 100 m sits at the edge (p 0.058) and is explained by developed path share. No bent
shape survives; wind, fuel, canopy and moisture inputs all fail. Shapes on 4 fires, not graded leads.

### First forward forecast scored (10 Dec 12:44 PM ET): wind T9 lee fix

Forecast written at 12:25 PM ET: a perfect lee-side fix buys at most 0.055 ln all-point (-0.004 to 0.098).
The wind thread's T9 (Smagorinsky Cs tuned for lee points): Cs 0.076 improved the lee points (|median| 0.217 to
0.140) and bought 0.001 all-point (inside the range); the tuner's own pick, Cs 0.05 on its bound, lost 0.052
(below the range: a fix can also break other points, which a ceiling does not cover). T9 failed its own rule.
Record: 4 of 6 scored inside. Bent read on the Cs 0.076 table (`wind_t9.json`): side wall is still a step
(no wall alongside +0.62 / +0.32, wall alongside -0.27 to -0.34; p 0.001); forecast on record for a side-wall
switch on that table: at most 0.100 ln (0.030 to 0.147) of a 0.308 typical miss; lee wall still bent (0.071).

## Loop cycle 4 (10 Dec, ~1 PM ET)

- **U1d missed** (A10/A11): the formula search's clustered null with 99 copies: false 2 %, power 62.5 % (bar
  70 %). It stays off; `scan.screen` and `shape_screen` remain the chance checks for grouped tables.
- **Street ponding** (new table from that thread, 10 sensors, one storm): nothing statistical is possible. A
  physical-limit forecast is on record for its roofs-to-sewer probe: the median miss does not drop (3.90 in to
  4.0 to 4.7 in; range -1.8 to +1.6 in), the mean miss improves 0.4 to 0.8 in, because two under-predicted
  sensors get worse.
- **Heat cold nights** (heat thread's Protocol 43H table; `physics/sweep38/heat_p43.py`): night city-hours run
  -0.82 K; RMSE 1.24 K, 0.93 K once the mean is removed. The bias is the lever: any condition-shaped fix (mixing
  depth, wind, cloud, bent or straight) buys at most 0.02 K at night. Calm, clear, shallow nights (25 % of night
  hours) run -1.31 K against -0.66 K on other nights, in 5 of 7 cities (not Bern or Zurich). Against the heat
  thread's 0.05 K pooled bar: removing the whole night mean buys at most 0.077 K; a knob acting only on the
  calm-clear-shallow class at most 0.047 K (0.035 K if it does half). Forecasts logged for c3a, c3c and that knob.

### Wind T10 scored and the T11 read (10 Dec 2:25 PM ET; `results/physics/sweep38/wind_t11_open.json`)

T10 (wall-law constant tuned) delivered 0.003 ln against the side-wall ceiling 0.063 (-0.067 to 0.095): inside.
Record: 5 of 7. Read for T11 on the t8 seed 0 table (105 points): the error is not spread by wall class, it is
concentrated in **the two rows at y <= 0.02 (20 points): mean +1.65 and +1.27 ln (model 4 to 5 times too slow)**;
the other 85 points average about -0.2 (model ~20 % too fast). The lee class miss is the same thing (lee points
at y <= 0.02: +2.09, +1.84; other lee points +0.1 to +0.2). Ceilings on the all-point median |ln| (0.309): fixing
the open class (17 points) 0.001; a level fix on the wall-side class (63 points, -0.23) 0.145 (0.10 to 0.18);
removing the all-point mean makes it worse. One case, positions not independent.

### Wind on grids that resolve the canyon (10 Dec 3 PM ET; `physics/sweep38/wind_grids.py`, `wind_grids.json`)

The wind thread traced the 8-cell "two rows 4 to 5 times too slow" to grid resolution (canyon median ln +1.57 at
8 cells/H, +0.53 at 16, about 0 at 24, 32 and refined 16). On the 2 Dec runs at 24, 32 and refined 16 cells/H
(before the force fix and slip walls; same 105 points): median |ln| 0.18 to 0.22, 50 to 58 % of points within
25 %. What is left, the same on all three grids: (1) the row beside the canyon axis (y 0.04, 10 points) runs
45 to 60 % too fast and does not improve with refinement; (2) on the vertical profile the model is 15 to 40 %
too fast inside the canyon (z 0.03 to 0.07) and 20 to 45 % too slow at roof level (z 0.09 to 0.11): too much
mixing across the roof shear layer; (3) a general level about 8 % fast. Near-wall is a small step
(+0.06 to +0.16 against -0.16) and a perfect fix buys under 0.04 ln. No single-input fix on the pedestrian plane
buys more than 0.04 of a ~0.2 miss. Lesson for the record: the 8-cell sandbox ceilings logged earlier today
(lee, side wall, open class, wall-side level) describe that grid, not the model.

### Heat cycle 3 scored (10 Dec 3:15 PM ET) and the sweep forecast

Scored on the basis the forecasts were made on (city-hour pooled RMSE, before 1.140 K), recomputed from the heat
thread's tables:

| forecast | range | measured | |
|---|---|---|---|
| c3c station node | 0.042 (0 to 0.077) | -0.008 | **below the range** |
| c3f canyon-top exchange x0.4 in the dark (night-only ceiling 0.077, not a named forecast) | 0 to 0.077 | 0.136 | **above the range** |
| c3a blending height; stable-night slab knob | | not run / never built | void |

Record: **5 of 9 inside.** Two faults of mine, both about the yardstick rather than the statistics: (1) the
ceiling covered the night window only, and c3f also lifted the evening (-0.73 to -0.36 K), so a "ceiling" was
beaten; (2) I forecast on city-hour means while the thread scores sensor-hours (its c3f gain is 0.058 K, mine
0.136 K for the same run). The range also had no room below zero for a fix that does nothing. Rules added: a
forecast is made on the thread's own score and scoring windows, and a ceiling states which rows the fix may
touch. The heat thread's own read, which the table could not have told me: knobs that move the slab or the
background cancel through the station anchor; only street-versus-slab physics moves the anchored error.

Also void: three ceilings written on the 8 cells/H wind table (open points, wall-side level, side wall on Cs
0.076). The wind thread showed that table is dominated by a grid effect and stopped T11; no outcome existed.

**Forecast on record for the heat sweep of GTOP_SCALE_NIGHT 0.2 to 0.7** (`physics/sweep38/heat_gtop.py`, on the
heat thread's sensor-hour RMSE; each sensor-hour moves linearly between scale 1.0 and 0.4; a third run, c3e,
checks the line: night mean predicted -0.32, actual -0.34): the curve is flat at the bottom. Best scale 0.35,
gain over c3f **0.000 K (0 to 0.021)**, no chance of 0.05. Scale 0.2 brings the night mean to about zero but the
pooled error does not fall (1.736 against 1.732) and only 4 of 7 cities improve; above 0.5 it gets worse.

## Heat: sweep scored and the Melbourne exam forecast (10 Dec, about 3:55 PM ET)

- Sweep of the night canyon-top scale: the one point run below 0.4 (0.25) scored 1.749 K against my line's 1.733 K, wrong on the worse side (night bias overshot to +0.18 K, Zurich 0.08 K worse). The heat thread keeps 0.4, so tuning bought 0, which is inside the logged range (0 to 0.021 K). The range held; the straight-line response below 0.4 did not.
- Held-out exam (City of Melbourne street sensors, halfpair against night scale 0.4), written before any Melbourne score (`physics/sweep38/heat_exam.py`): pooled sensor-hour RMSE change -0.066 K (10th to 90th percentile -0.162 to +0.024 K); chance of the 0.05 K gain 62 %, of no window worse by 0.05 K 75 %, of passing both about 50 %. Basis: across the 7 DEV cities the gain follows the night cold bias before the fix (slope 0.115 K per K, scatter 0.044 K), read at Sydney's night bias (-0.54 K). What decides it is Melbourne's own night bias: colder than about -0.6 K passes, warmer than about -0.4 K repeats Zurich.

## Wind: the roof shear layer over the cross-flow canyons (10 Dec, about 4:10 PM ET)

Asked by the wind thread before it builds a shear-aware eddy viscosity (WALE or Vreman). `physics/sweep38/wind_roof.py`, tables from 2 Dec (before the force fix), T21 1H, columns at y = 0.

| grid | roof level z 0.09-0.11 | in canyon z 0.03-0.07 | contrast (range) | mid-canyon, in canyon | beside the walls, z 0.01 |
|---|---|---|---|---|---|
| G24 | +0.45 | -0.28 | 0.73 (0.55 to 0.91) | -0.47 | +0.66 |
| G32 | +0.32 | -0.27 | 0.60 (0.43 to 0.76) | -0.42 | +0.43 |
| RB_A16 | +0.25 | -0.31 | 0.56 (0.46 to 0.67) | -0.43 | +0.31 |

(ln measured / model; + = model too slow.)

- The contrast does not shrink with the grid (0.56 to 0.73 from 24 cells up), so it is the right sandbox score. The roof-level half is easing with refinement (+0.45 to +0.25; over the blocks themselves +0.20 to +0.11); the in-canyon half is not (-0.27 to -0.31).
- New detail: inside each canyon the model is too fast mid-canyon and too slow beside both walls at pedestrian height. The vortex looks too much like solid-body rotation. A fix that only slows the canyon evenly buys nothing on the pedestrian plane (-0.03 to 0.00); making all 30 canyon points exact buys 0.06 to 0.10 of 0.18 to 0.22. Forecast logged for the pedestrian median on RB_A16: +0.02 (-0.03 to +0.06).
- The y 0.04 row follows the in-canyon residual at the same x (rho +0.47 across 30 point-grids, not independent) and not the roof-level one (rho +0.02). It sits inside the same canyons near their open end and runs 0.3 to 0.5 faster than the centreline: same canyon-core cause plus an exchange through the canyon's side opening. Three grids cannot separate those two.
- Terms committed as `physlib.terms.WIND_ROOF`: `shear_band` (rho +0.31 to +0.36 on the three grids), `below_roof` (-0.42 to -0.57), `canyon_mid` on the pedestrian plane (-0.28 to -0.39). Signs agree on all three grids; no chance check yet (78 column points per grid, 10 columns).

## Heat: Melbourne exam scored (10 Dec, 4:23 PM ET)

Scored once by the heat thread: pooled change -0.060 K against the forecast -0.066 K (range -0.162 to +0.024), a PASS by 0.010 K; no window worse by more than 0.005 K. Melbourne's night bias before the fix was -0.84 K, the cold side where the rule said it would pass. Record: 7 of 11 inside.

What is left, first read on the tables in hand (c3f, afternoons): the 7 DEV cities are not uniformly cold in the afternoon. City means run from -1.46 K (Zurich, which holds 43 % of the rows and sets the pooled -0.5 K) through -0.56 (Biel), -0.48 (Bern), -0.24 (Ghent), +0.17 (Amsterdam), +0.20 (Rennes) to +0.76 K (Basel). Melbourne's +0.73 K sits inside that spread, next to Basel, so the opposite sign is not yet evidence of a climate term: it is one more city-level offset, and 8 cities cannot test a climate input. Candidate to test on Melbourne's own rows: sea breeze (sensors near the bay, anchor stations inland), read as afternoon error against wind direction at the anchor.

## Heat afternoons, Zurich and Basel (10 Dec, about 4:35 PM ET; rule A12)

`physics/sweep38/heat_afternoon.py`, c3f model, 46 days each, e = model minus sensor.

- Weather inputs: none named. Nothing passes in both cities. Sun passes in Zurich alone (rho -0.64, family p 0.006: sunnier afternoons run colder) and not in Basel (-0.08).
- Site inputs: built share and tree share pass in both cities with the same sign (built50 +0.54 Basel, +0.35 Zurich; tree50 -0.54, -0.36; family p 0.001 each). The model is warmer than the sensor at built sites and cooler at treed sites, so its afternoon built-versus-tree contrast is too strong. That is the opposite sign to a sun-heated sensor, so it is not the sensor-radiation effect of Protocol 38. Per-sensor afternoon means spread 0.89 K (Basel) and 1.46 K (Zurich).
- Not a rule result, two cities only, but the largest number on the page: the hourly anchor increment averages -1.20 K in Zurich afternoons and +0.13 K in Basel. Zurich's afternoon bias is -1.46 K, Basel's +0.76 K. Zurich's anchor is the median of five stations including LAEGEREN (ridge top, about 870 m) and ZUERICH-FLUNTERN (hill); Basel's is Binningen plus the airport. Most of the Zurich-to-Basel gap (2.2 K) is the anchor (1.3 K). In both cities the error is largest at noon and fades by 5 PM (Zurich -2.08 to -0.46, Basel +1.06 to +0.24).

## Heat: sea-breeze test on Melbourne afternoons (10 Dec, about 4:45 PM ET; rule A12)

`physics/sweep38/heat_seabreeze.py`, night04 model, 9 sensors, 89 summer days (exam set, scored once, now spent). NAMED by the rule: afternoons with wind off the bay (75 days) run +0.95 K warm, afternoons with offshore wind (14 days) run -0.43 K; difference 1.38 K, p 0.011 with days as units, same sign at all 9 sensors, and it holds inside each cloud class. The anchor increment is the same on both kinds of day (-0.66 K), so the stations inland are not carrying the bay's cooling to the city sensors. The bias is largest with light onshore wind (+1.33 K in the lowest wind quarter, +0.64 K in the highest), the pattern of a thermally driven breeze.

Size, honestly: afternoon sensor-hour RMSE 1.74 K; removing the two wind-class means gives 1.50 K, but removing one overall mean already gives 1.57 K. Only 14 offshore days. The model card already lists sea-breeze fronts as out of scope.

## Heat afternoons: three follow-ups (10 Dec, about 5:05 PM ET)

**My Zurich anchor-height lead failed.** The heat thread tested it under its Protocol 44: pooled -0.016 K against a 0.05 line, Zurich 0.046 better, Bern 0.071 worse. Every Zurich station, the airport included, reads colder than the model station in the afternoon (-0.75 to -1.70 K, ridge -5.0), and the median already ignored the ridge. So Zurich's -1.2 K afternoon level is the model station running warm by day, not the station mix. My "about -0.3 K" was conditional on the level going to zero, which the fix could not do. Counted as a missed lead.

**The model's afternoon street-to-street spread has no skill in Zurich or Basel** (`heat_contrast.py`). Per sensor, the afternoon error rises about one for one with the model's own contrast (slope 0.92 Basel, 1.20 Zurich; rho +0.69, +0.51). Scaling the whole contrast does not transfer (Basel wants 0, Zurich 1, because the level differs). Scaling only each sensor's departure from the network's hourly mean does: best scale 0.05 (Basel) and -0.23 (Zurich), and the other city's value buys 0.098 K and 0.116 K of afternoon RMSE; sensor spread 0.89 to 0.70 K and 1.47 to 1.29 K. Pooled over all hours that is about 0.03 K (forecast 0.01 to 0.06), under the 0.05 line unless mornings add. Limits: two cities, both Swiss, one model version; per-sensor offsets that are mounting or calibration add scatter but would not make the slope 1.

**Melbourne: the nearest station removes the bay bias** (`heat_anchor.py`, rule A13 pushed first; a fit, not a test). Onshore afternoons, station minus model station: Olympic Park (3 km) -1.65 K, Essendon +0.25 and -1.08 K (two ids at one airport that disagree by 1.3 K), Viewbank (14 km) +0.13 K. With the distance-weighted median (Olympic Park 76 % of the weight) Melbourne afternoons go from 1.742 to 1.243 K RMSE, bias +0.75 to -0.16 K, onshore +0.98 to -0.04, offshore -0.23 to -0.67; 7 of 9 sensors better. No sea-breeze physics needed for this set. All-hours and the 7 DEV cities are the heat thread's to score.

## Heat: the distance-weighted anchor failed on Ghent (10 Dec, about 5:30 PM ET)

Scored by the heat thread under its Protocol 45: Melbourne 1.296 to 1.238 K (0.058, inside my 0.03 to 0.25, low end); 7 DEV cities pooled 1.732 to 1.687 K (0.046 better, outside my 0.00 +- 0.03 on the good side); Basel 0.164 better, Ghent 0.175 worse, so the rule FAILS (no city worse by more than 0.02 K). Record: 8 of 13 inside.

What it shows: which station anchors a city moves that city by up to 0.17 K either way, more than any physics switch this cycle, and distance picks wrong in Ghent. What it does not allow: only four DEV cities have more than one station, and one of them (Basel) carries the whole pooled gain. A selector rule fitted on four cities cannot be told from a coin. Before any new rule: a station-level table (each station as the lone anchor, score by window, with the station's setting), about 17 rows, and a station-only cross-check that needs no street sensors (predict each station's increment from the others under each rule), which can use many more cities.

## Heat: station QC passes (10 Dec, about 5:45 PM ET)

Rule A14, scored by the heat thread under its Protocol 46: PASS. 7 DEV cities pooled 1.732 to 1.700 K (0.032 better; Zurich 0.063 better with LAEGEREN dropped, nothing else touched). Melbourne all hours 1.296 to 1.146 K (0.150 better with id 94864 dropped), afternoons 1.735 to 1.383 K. Both results are outside my ranges on the good side (forecasts 0.00 and 0.04): I under-priced how far one bad station pulls a median of four or five. Record: 8 of 15 inside. My ranges for anchor changes have been too narrow three times in a row and are to be widened.

The heat thread's extra check matters: the same rule on station readings alone (no model) also drops Olympic Park and makes Melbourne worse, because the bay signal is real. QC has to use departures relative to the model's station values. It cannot go into the shipped model as is (anchoring happens online); that is a design question the heat thread has written down.

## Loop cycle 5: station-only cross-check of anchor rules (10 Dec, about 6:10 PM ET; rule A15)

`physics/sweep38/anchor_xcheck.py`, chart `p38_station_check.png` (drawn from `anchor_xcheck.json`). 37 station clusters scored (the rule allowed up to 60; the per-country cap and the 60 % coverage clause left 37), 4 to 10 stations each, summer 2024, each station predicted from the others. Plain median misses by 2.45 K on average (1.52 K in the 21 flat clusters, 3.68 K in the 16 with 150 m or more of relief).

| rule | mean change vs plain median | clusters better | verdict |
|---|---|---|---|
| R1 height-corrected median | +0.691 K (0.437 to 0.950) | 68 % | PASS |
| R2 distance-weighted (5 km) | -0.222 K | 43 % | fail |
| R3 obs-only QC | -0.014 K | 41 % | fail |
| R4 nearest station | -0.386 K | 22 % | fail |

- Distance is the wrong selector everywhere, not just in Ghent: weighting by distance loses in flat and hilly clusters alike, and the nearest station alone is better in only 10 % of flat clusters. Retire distance-based anchor rules.
- Height correction is all relief: +1.59 K in hilly clusters (81 % better), +0.009 K in flat ones. The median cluster gains 0.03 K. This does not contradict the heat thread's failed Protocol 44: there the increments were already taken against the model's value at each station.
- QC on readings alone does nothing (-0.014 K), matching the heat thread's finding that the QC which passed has to be judged against the model.
- Forecasts: R2 and R4 came out as written; R3 inside (within 0.03 K); R1 outside on the good side on the mean (0.69 against 0.02 to 0.10) because mountain clusters are 43 % of the sample, which I did not anticipate. Record: 9 of 17 inside.
- Limits: a station is not a street; the sample leans on Swiss, US, Canadian and Australian places; one summer.

## Loop cycle 6: street ponding, roofs to the sewer (10 Dec, about 6:30 PM ET)

Scored by the street ponding thread on 7 New York sensors, storm of 30 Oct 2025 (rows: branch `claude/project-thread-0nuguk`, `physics/pluvial_round2/probe3-rows.csv`). Read here with `physics/sweep38/pluvial_rs.py` (`results/physics/sweep38/pluvial_rs.json`). Chart: `figures/p38_ponding_rs.png`.

- **Forecast held.** Median |miss| 3.90 to 4.13 in: gain -0.23 in against a forecast of -0.76 (range -1.77 to +1.55). Mean |miss| 5.49 to 5.10, bias +4.57 to +2.95 in. Forecast record: 10 of 18 inside.
- **The mechanism matched its physical limit.** Depth drop tracks roof share (rho +0.96). Drop over share is 0.4 to 0.9 at six sites, between the half and full limits. Ocean Pkwy dropped 2.5 times its share because its sewer stopped surcharging (1114 s to 0).
- **Paired read (`causal.delta_screen`, exact permutation, 17 inputs): nothing named**, family p 0.32. `to_net_m3` alone reaches rho -0.82 (p 0.03) and does not survive the family. No lead.
- **Left over:** five sites too deep (Linden +11.5, Utica +6.2, Gun Hill +5.1, 51st +2.9, E 108th +2.5 in; three of them sensors that read 0) and two too shallow (Bell -4.1, Ocean -3.4). Seven rows from one storm cannot name a cause.
- **Asked for in the second storm's rows** (inputs first, per the residual gate): the dip's depth in a second independent ground source, model depth at the sensor's own cell and its distance to the pool maximum, first-wet time for model and sensor, and every probe-3 column with the event id.
- **Declared before the second storm (20 Aug 2026, runs overnight):** at the 7 common sensors the residual keeps its sign at 5 or more (chance alone 23 %), so the error is mostly site-fixed. Under 5, rain input or sewer state leads instead.

## Loop cycle 7: forecast for the real catch basin probe (10 Dec, 6:50 PM ET, written before any run)

The street ponding thread will rebuild five New York sensor sites with the city's real catch basin map (probe CB, rule in FloodSim `benchmarks/pluvial/FASTLOOP.md` A6.1: keep if median |miss| over the 5 falls 1 in or more against the roofs-to-sewer baseline). Their per-sensor numbers (assumed grate and real basin height above the dip's low point, sensor ground height, pool maximum) give a simple reading: **sensor depth = pool level minus the sensor's ground height above the low point**, which reproduces Bell (21.8 - 14.9 = 6.9), Linden (22.3 - 10.9 = 11.4) and Utica (13.5 - 2.3 = 11.2). Every pool stands 9 to 14 in above its grate, so the pools are held up by grate or pipe capacity, not by grate height alone.

Forecast, sensor depth before to after (measured):
- Linden 11.5 to 5 in (range 0 to 9; sensor 0). Grate-limited with pipe room, basin 4.2 in lower, more basins. The largest mover.
- Utica 11.2 to 10.5 (9 to 11.5; sensor 5.0). Pipe-limited, basin only 1.6 in lower.
- Bell 6.9 to 5.4 (2.9 to 6.9; sensor 11.1). Gets worse.
- Wallabout and W 125th: sensor cell stays at 0 (sensors 18.1 and 0). No change in miss.
- **Median |miss| over the 5: 6.2 to 5.5 in, gain 0.7 (range 0 to 2.2). Chance the keep rule passes: 35 %.** Mean |miss| improves about 1 in, carried by Linden.

Inputs-first flag from the same numbers: the model's lidar dip is far deeper than the city's 2017 lidar at W 125th (15.0 vs 0.7 in), 51st Ave (44.8 vs 3.6), Ocean Pkwy (13.6 vs 4.0), Linden (20.5 vs 11.9) and Bell (17.6 vs 11.8). Ground shape is a larger input error than basin position at those sites and is not changed by this probe.

Note, 6:45 PM ET, still before any run: the thread cut the probe to Linden, Utica and Bell (3 runs). The median forecast over those three is unchanged: 6.2 to 5.5 in.

Restated, 7:10 PM ET, still before any run. The thread corrected two inputs: on the solver's 2 m ground the real basin at Linden is only 2.0 in lower than the assumed grate (not 4.2), and the rebuilt networks have 8 to 20 % more grates, not 1.8 times. Its ground check also dropped the lidar lead (the two surveys agree within 0.5 in over each dip; the gaps were stray curb cells, a construction pit and a measuring error), so the inputs-first flag above is withdrawn. New forecast for the 3 runs: Linden 11.5 to 9.5 in (6 to 11.5), Utica 11.2 to 10.5 (9 to 11.5), Bell 6.9 to 5.0 (2.5 to 6.9, worse). **Median |miss| 6.2 to 6.1 in, gain 0.1 (range -0.5 to +1.2); chance the keep rule passes: 10 %.** The first version (gain 0.7, 35 %) stays on the page as written and is not the one scored.

## River: surveyed-bed carve at full strength scored (10 Dec, 8:40 PM ET)

The river thread's full set (4 gauges, signed error before to after): MN +0.477 to +0.321, NH +0.738 to +0.561, NY +1.121 to -0.505, PA -0.042 to -0.164 m. Median |error| 0.607 to 0.413 m: **gain 0.194 m against a forecast of 0.08 (range -0.32 to +0.39): inside.** The forecast's warning also held: New York overshoots (too deep by 1.1 m becomes too shallow by 0.5 m) and the Pennsylvania control drifts the wrong way. The thread's paired read on 4 sites named nothing (family p 0.36). The 0.4 strength carve runs overnight; my forecast for it stands at 0.52 m gain (0.14 to 1.06), which now looks too high next to the thread's own 0.44 m median (gain about 0.17). Forecast record: 11 of 19 inside.

## Fire: forecast for the green-farmland switch on Almeda (10 Dec, 8:50 PM ET, before its runs)

From the fire thread's numbers only, no table yet. Green farmland under the 20 % curing cutoff covers 31 km2; the model's escaped seeds burn 566 to 700 km2 where the real fire burned about 13; most of the excess is forest (272 km2) and grass (162 km2) in the hills. Removing the green fields takes out at most 31 km2 directly (5 %), plus whatever sits in their shadow. **Forecast: burned area of the escaped seeds falls 8 % (range 3 to 25 %), still more than 30 times the real fire; under a 5 % chance that it changes Almeda's verdict.** Low confidence: I have not seen where the fields sit relative to the corridor. Asked of the fire thread for the two reads it wants priced: one row per over-burned cell (or 36 map tiles per seed) with arrival hour, fuel class, the green flag, distance along and across the corridor axis, and the head, flank or back label.

## Fire: Almeda reads back, and a forecast for the fire-shape arms (10 Dec, 9:00 PM ET, before any run)

The fire thread's reads on saved runs (FireSim 7448443, `results/fl8_almeda_runaway/BANDS.md`): 628 km2 over-burned, mean of 4 seeds. Both things I declared at 8:50 PM held: 69 % of the over-burn arrives after hour 12 (432 of 628 km2), and before hour 12 the flanks hold far more than the head (153 against 42 km2 in the corridor frame). These were stated as expectations, not ranges, so they are not in the numeric record.

Forecast for the two shape arms (length-to-breadth ratio 4 today): width scales as 1 / LB, so the geometric limit is -50 % of over-burn for arm b (LB 8) and -31 % for arm c (Canadian grass formula, LB about 5.8 at 9 to 12 m/s). Over 72 hours the wind turns flanks into heads and embers restart the fan, so I take about 60 % of the limit.
- **Arm b: over-burn falls 30 % (range 12 to 48); flank 325 to 210 km2.** Area ratio about 48 to 34 times the real fire. Pass chance against the fast-loop rule 25 % (10 % if the area clause applies to Almeda itself).
- **Arm c: over-burn falls 16 % (range 5 to 30).** Pass chance 15 %.
- Risk I cannot price: a narrower start may leave more seeds dead at ignition inside town.
- With 69 % of the over-burn after hour 12, scoring at the hour the real fire stopped is worth more than either arm.

## Fire: shape sandbox failed; forecast for halved ember scatter (10 Dec, 9:05 PM ET, before any run)

Sandbox LB-S1 failed on every arm (FireSim 4482770): far-burn ratio 0.81 for arm b and 0.85 for arm c, close to my -30 % and -16 % but on a sandbox proxy, so the two shape forecasts are marked not scored (the arms never ran on Almeda). In the sandbox the sideways escape came from embers and houses, not the ellipse. The fire thread's scoring-only read at 17.25 h: 298 km2 burned against 23 measured, AUC 0.482, and 97 % of expected house loss already in place, so an earlier stop does not fix the house miss. My "score earlier" suggestion is answered: no.

Forecast for ember scatter `sig_theta` 0.2 to 0.1 rad: the fan's half-angle is about 14 degrees from the ellipse plus 11.5 from scatter (18 together); halving scatter gives about 15, so width falls 17 % at most by this route. **Almeda over-burn at 17 h falls 12 % (range 3 to 30), 298 to about 262 km2. AUC 0.482 changes by +0.01 (-0.02 to +0.05); chance of the +0.05 pass: 8 %. ET's area falls 5 % (-15 to +3), which is the wrong way for a fire the model already under-spreads.**

## River: the 0.4 strength carve scored, and my forecast missed (10 Dec, 10:55 PM ET)

The river thread's result: MN +0.381, NH +0.639, PA about -0.09 m; New York has no valid score (the run was not steady on its 1.8 % slope). On the three scored sites the median |error| went 0.477 to 0.381 m, a gain of 0.096. **My forecast was 0.52 (range 0.14 to 1.06): a miss, on the low side.** The thread's own linear estimate (gain about 0.17 with NY, about 0.1 without) was closer. Why mine was wrong: it took the best cap from a curve dominated by New York, the one site where the full carve overshoots, and New York then dropped out. Lesson: a forecast that rests on one site says so, and gives the number without that site. New York at full strength, rescored on always-wet cells, is about -0.66 m, which moves the full-strength 4-site median to about 0.44 (gain 0.17, still inside its range). Forecast record: 11 of 20 inside. The thread's optimizer suggests strength 0.9; its next probe tests carve length and route.

## Loop cycle 9: the wind thread's T12 GPU table (11 Dec, 1:55 AM ET)

T21 1H refined, 16 cells/H, walls off, with the force fix and the height-shaped inflow, against RB_A16 (same grid, before both). Scripts `physics/sweep38/wind_t12.py`; results `wind_t12.json`, `wind_t12_street.json`. One tunnel case, one seed: DEV, sandbox-grade.

- **Roof layer: unchanged.** Profile contrast (roof-level residual minus in-canyon residual) 0.56 before, 0.55 on T12 (roof +0.21, in-canyon -0.34). The inflow and force changes did not touch it. No numeric forecast of mine existed for T12 itself; the shear-aware eddy viscosity forecast stays open.
- **Screen on the 105 pedestrian points:** `near_wall` is named more strongly than before (rho +0.42, family p 0.001; RB_A16 +0.30), `side_wall` p 0.015, `cells_to_wall` bent only. Binned gains are 0.03 to 0.04 each.
- **What separates the too-fast street-entrance points.** They are not a class of their own. Three things are wrong with how the model spreads speed across the street (y 0.05 to 0.15), and one model-only input sees all three: `rel_pred`, the model's speed at a point over its own mean across the street at that x (rho -0.75, family p 0.002 with the x-station as the unit; -0.74 on RB_A16). Where the model's own cross-street profile is high, the model is too fast.
  1. Entrance (x -0.14 to -0.10): the model has two fast streams 0.3 H off each wall with a dip between them; the tunnel has one stream peaked at the centre. Ratio of the 0.3 H rows to the centre: model 1.39, 1.34, 1.17 against measured 0.90 to 0.94. RB_A16 had 1.12 at the same place, so T12 made this worse by slowing only the centre. Gone by x -0.06.
  2. Mid-street to two-thirds along: the model's stream sits 3 to 7 mm (up to 0.07 H) toward the inner wall. Inner half 9 to 35 % too fast, outer half up to 39 % too slow at x 0.04 to 0.08. Present before T12 (up to 9 mm).
  3. Flux: the model carries 5 to 10 % too much through the street, 18 to 22 % at x 0.10 and beyond.
- **Ceilings on the all-point median |ln| (0.185):** the measured cross-profile at the model's own flux, 0.084 (to 0.101; within 25 % up 19 points); the entrance twin-stream rows alone, 0.026; the sideways tilt alone, 0.006. Forecast logged for any switch aimed at this: 0.03 (0 to 0.084).
- Reading: the model keeps sharp sideways structure in the street that the tunnel smooths within half a block. Chart `figures/p38_wind_street_profile.png`.

## Street ponding: real catch basins at Linden scored, and two split-run forecasts (11 Dec, 6:20 AM ET)

One valid run (FloodSim 4ec22d3, FASTLOOP A6.4). Sensor depth at Linden: 11.5 in with roofs to the sewer, 5.0 in with the real basin map (sensor read 0). **My restated forecast was 9.5 (6 to 11.5): a miss. The first version, 5 (0 to 9), was right.** The restatement halved the effect because the basin was only 2 in lower on the solver grid; it ignored that the same build changed how many basins share the dip (seven, where one assumed grate had been full) and the pipes behind them. The 3-site median forecast cannot be scored from one run. Forecast record: 11 of 21 inside.

The thread calls the result unsettled, for the reason flagged before the run: one real outfall 124 m from the sensor carried nearly all of the dip's water, draining freely although its pipe sits below bay level for the whole storm. Two split runs follow. Forecasts, written before either is built (sensor depth at Linden, RS 11.5 in):
- **Real basins on the assumed pipes and outfalls: 6.5 in (4 to 10).** The assumed pipe never came within 4.5 ft of full and the single grate was the limit, so most of the fall should stay.
- **Real basins and pipes with the bay level on the outfalls: 7.5 in (5 to 11).** Low confidence: I do not know the dip's height above the bay during the storm.

Restated, 11 Dec 6:50 AM ET, before the run: the second split run changed. The outfall discharges to a pond that peaked at 0.22 m in the run, not to the bay, so the run is the real network with the pond's own level at the outfall. A pond that low barely holds the pipe back. **Forecast: 5.3 in at the sensor (4.5 to 7), against 5.0 in with the free outfall.** The 7.5 in version was for a bay-level run that will not happen. The first split forecast (6.5 in, 4 to 10) stands.

## Street ponding: both Linden split runs inside; forecast for the other sensors (11 Dec, 7:50 AM ET)

Scored by the street ponding thread (FloodSim adfa232, FASTLOOP "A6.5 result"), sensor depth at Linden: roofs-to-sewer baseline 11.5 in; real basins on the baseline's own pipes 5.2 in (forecast 6.5, range 4 to 10: inside); real network with the outfall on the pond 5.0 in (forecast 5.3, range 4.5 to 7: inside). **Basin positions carry 6.3 of the 6.5 in fall; the outfall does nothing.** Eight basins within 60 m share the inflow (combined peak intake 454 L/s against 319 with the three assumed grates). Still a false alarm at 5 in where the sensor stayed dry. Forecast record: 13 of 23 inside.

Forecast for real basin positions at the other sensors, before any run. Rule from Linden: a site moves a lot when its grate is full and its pipe is not backed up, little when the pipe is the limit. Depth at the sensor, baseline to real basins (measured):
- Gun Hill 5.1 to 3.0 in (1 to 4.8; sensor 0). The most Linden-like site; run it first.
- E 108th 2.5 to 1.5 (0.3 to 2.5; 0). 51st 4.0 to 3.2 (2 to 4; 1.1).
- Utica 11.2 to 10.5 (9 to 11.5; 5.0). Pipe backs up, so little change.
- Bell 6.9 to 6.0 (4 to 7.2; 11.1) and Ocean 1.1 to 0.5 (0 to 1.1; 4.5): both get worse, because they already read too shallow.
- **All 7 sensors: median miss 4.1 to 3.9 in (gain 0.2, range -0.5 to +1.2), mean miss 5.1 to about 3.7, lean toward too-deep +3.0 to about +1. Chance of a 1 in median gain: 15 %.** Real basins fix the false alarms and expose that the two wet sensors are short of water for another reason.

## Input Monte Carlo on every model (A16, 11 Dec, about 9:30 AM ET)

Asked by Kyle. The tool (`physlib.inputmc.input_budget`) was built with the residual gate on 10 Dec but had not been run on the models. Rule and input spreads were pushed first (A16, b20a06e). Script `physics/sweep38/input_budget.py`, results `results/physics/sweep38/input_budget.json`, chart `physics/figures/p38_input_budget.png`.

What it is: for each model, the engine's own prediction at each site plus the change the engine showed when an input was changed in a paired run (or a stated relation), with every input drawn 2,000 times from its uncertainty. **share** = spread from inputs alone over the squared miss. 50 % or more reads "inputs first". It is a first-order check, not a rerun of the engines.

| Model | Sites | Typical miss (RMS) | Spread from inputs | Share | With measurement error | Verdict | Largest input |
|---|---|---|---|---|---|---|---|
| Street ponding | 7 sensors | 5.8 in | 2.4 in | 17 % | 18 % | not the inputs | sensor-cell ground height, then rain |
| River levels | 23 gauges | 1.23 m | 0.45 m | 13 % | 13 % | not the inputs | channel roughness (assumed 25 %) |
| Tidal flooding | 23 sensors | 2.7 in | 2.7 in | 97 % | 100 % | **inputs first** | ground height and tidal datum, about equal |
| Storm surge marks (gauge only) | 855 marks | 0.69 m | 0.10 m | 2 % | 2 % | not the inputs | datum |
| Flooding at house walls | 16 marks | 1.07 m | 0.24 m | 5 % | 5 % | not the inputs | rain total |
| Street wind (tunnel, T12) | 104 points | 0.31 ln | 0.09 ln | 9 % | 12 % | not the inputs | probe position across the street |
| Fire spread (Almeda) | 1 fire | 2.56 ln area | 0.67 ln | 7 % | 7 % | not the inputs | wind speed |
| Street heat | 7 cities | 1.72 K | 0.26 K | 2 % | 25 % | not the inputs | (measurement: fixed per-sensor offsets) |
| Hurricane track 24 h | 746 forecasts | 77 km | 14 km | 3 % | 22 % | not the inputs | start position |
| Hurricane track 72 h | 501 forecasts | 181 km | 5 km | 0 % | 3 % | not the inputs | |
| Ground movement (corrected, see below) | 34 GPS stations | 2.4 mm/yr | 0.5 mm/yr | 5 % | 9 % | not the inputs | radar rate noise |

Sea-level rise and compound flooding have no run with an input to vary.

Reading it:
- **Tidal** is at the limit of its inputs. With the onset level taken from the map, the ground height (10 cm) and datum transfer (9 cm) give as much spread as the whole remaining miss. Better ground at each sensor (a surveyed curb height) comes before any new physics there.
- **Ground** (CORRECTED 11 Dec 9:25 AM ET): the first version read `radar_noise` and `gnss_noise` as rate noise in mm/yr. They are per-date scatter in mm. The ground thread caught it (gridzip-lab PR 60, `results/physics/ground_noise_units.json`): rate noise from each station's own series is about 0.5 mm/yr for the radar and 0.4 for GPS. Input share is 5 % (9 % with GPS noise), so ground reads "not the inputs" like the others, and the earlier claims (noise-limited, GPS cannot confirm below 2.5 mm/yr) are withdrawn. The excess sits at a few stations (NETP, P426, KTBW, OK05, OK07).
- **Street ponding, rivers, walls, surge, wind, fire, heat and hurricane** miss by far more than their inputs can explain. For these, more careful input data will not close the gap; the model itself has to change. That agrees with where the threads already are (catch basin positions and drains for ponding, the bed and downstream control for rivers, street cross-profile for wind, ember and fuel for fire, afternoons for heat).
- Street ponding has one caveat: the catch basin position effect is in the budget from one sensor (Linden, 6.3 of 11.5 in). If other sensors respond like Linden, basins move from "physics" to "input" and the share rises; the real-basin runs at the other sensors settle it.
- River: almost all the input spread is channel roughness, and its 25 % is assumed. Even at 50 % the share stays under one half.
- Hurricane: the forecast said "inputs first" at 24 h and was wrong on the declared inputs (start position 3 %). The verifying position's own uncertainty adds 19 %. The project's own cycle 1 figure (the reanalysis's storm placement is about 46 % of the 24 h squared miss) is a separate input that was not in the A16 list; with it, 24 h sits near the line. Recorded as a miss of the forecast.
- Heat: station choice (0.17 K per city) is tiny against 1.7 K; fixed per-sensor offsets (measurement side) are 23 %.

Forecast check (verdicts, not in the numeric record): 6 of 7 as forecast (tidal inputs first; ponding, river, wind, fire, heat structure remains); hurricane 24 h wrong.

Limits: sensitivities are linear and taken from few paired runs; inputs are treated as independent; several spreads are assumed and flagged in the JSON; fire is one fire; the street ponding and wall sets are small.

Correction note: the ground row above was wrong for about 25 minutes (units). Checked the other rows for the same mistake (a per-sample scatter used as the spread of a mean or a rate): none found; the wind averaging term was already converted from the split-half figure, and the heat station term is per hour on per-hour rows.

## Street ponding, two storms (11 Dec, about 9:55 AM ET)

Table: project files `flood-pluvial/two-storms-rows.csv` (ponding thread; 10 sensors, storms of 30 Oct and 20 Aug 2026; Ocean Pkwy August model run pending).

Declared tests, scored:
- Sign repeat (declared 10 Dec): 6 of 6 common sensors in keep the sign of their residual; the 5-of-7 line is met. Site-fixed error holds.
- Test 1 (dips at their spill level in both storms at 6 or more of 9): 5 of 9 (Linden, Gun Hill, E 108th, Utica, Bell). **Not met.**
- Test 2 (the storm in which a sensor flooded has the higher peak rain there, 6 of 7 needed): six sensors differ; peak 5-minute rain is higher in the flooded storm at 4 of 6, peak 15-minute at 3 of 6. **Not met.** Linden and Gun Hill flooded in August with the lower peak but the larger hour and total.

Read after the fact (not declared; four rain measures tried, so the family chance is about 0.05): across the 10 sensors the change in measured depth between storms follows the change in rain: rank correlation +0.74 with peak 5-minute rain (p 0.014), +0.72 with the total, +0.65 with the peak hour. The sensors move about 0.19 in per mm/h of peak 5-minute rain. The model's depth at the same sites moves 0.05 in per mm/h, a quarter as much. So the model is not wrong about which storm is worse; it is too stiff: its depth is set by the ground shape and barely answers the rain. Candidate causes to separate with inputs-first reruns: the dip filling to its brim in both storms (five sites), and street inflow reaching the dip regardless of intensity.

Forecast open: Ocean Pkwy August, low-point read (logged before the run).

Note, 11 Dec 10:02 AM ET (confirmed zeros): FloodNet publishes flood events only, so a zero is confirmed only with a logged event within 90 days each side (ponding thread, FASTLOOP A5.4). Under that flag only three sensors have both storms confirmed (Bell, Wallabout, 51st). All three show the sensor falling with the rain peak, which agrees with the rain-response read above but has no power on its own. The read stands as "post hoc, zeros unconfirmed", and the 90-day rule says nothing about October (no sensor logged anything in the 90 days after it). Held-out exposure passed on by the ponding thread: 133rd St is out of all four TEST/SEALED exams, and Linden, Utica and Ocean are out of the 20 May exam; nothing held by this thread uses those rows.

## River: can gauge-free inputs predict the hidden bed? (11 Dec, 1:50 PM ET)

Asked by the river thread after P9 (carving to the surveyed bed along the lidar-snapped channel took MN +0.32 to -0.21 m, NH +0.56 to +0.08, PA -0.16 to -0.20; median 0.32 to 0.20). First pass on what is already in `c2-sites.json` (23 DEV gauges; target = `deficit`, the lidar bed minus the lowest observed stage, which is not yet the surveyed-bed deficit): 20 gauge-free inputs screened with the family check. Nothing is named except site altitude (rank correlation -0.57, family p 0.050: lower sites hide more bed), which is borderline and not a mechanism. The regional depth estimates have no skill: BED-3 flight-day depth leave-one-out error 0.66 m against 0.67 m for the plain mean, and used as-is it over-carves by 0.61 m on average. So the present columns cannot stand in for a survey. Needed for a real screen: per gauge the surveyed deficit, lidar flat-water width and length, the lidar flight date with a flow estimate for that day that does not use the gauge, and land cover at the banks.

## River: bed-proxy screen on the river thread's table (11 Dec, 3:10 PM ET)

Table: FloodSim `benchmarks/cycles/c2/bedproxy/rows.csv` (2e35173; 23 DEV gauges, surveyed deficit = lidar low minus surveyed bed, 15 from a measured maximum depth, 8 estimated). Script `physics/sweep38/river_bedproxy.py`, results `results/physics/sweep38/river_bedproxy.json`.

**Declared forecast failed.** The hydraulic-geometry depth at the flight-day flow (17 gauges have a flow; 16 usable) is not the best term and does not beat the plain mean: leave-one-out error 1.05 m against 1.00 m (+5 %). Used as-is it gives 0.91 m error against 1.07 m for no carve at all.

Nothing gauge-free predicts the deficit:
- All 23: no term passes the family check. Best leave-one-out gains are about 10 % (altitude, reach slope, BED-3 depth), all family p above 0.1.
- The 16 with a flight-day flow: "bridge within 200 m" (rank correlation +0.75, family p 0.017) and "deficit was estimated" (-0.73, p 0.029) pass. They are the same fact: the estimated rows (stage minus 1.45 x mean depth) run lower than the measured ones and mostly lack a bridge. On the 15 gauges with a measured maximum depth the bridge term vanishes (-0.12) and nothing is named.
- So the one real signal is a method effect: the 8 estimated deficits are biased low against the 15 measured ones. Check that before using them as truth.

Reading: with 23 gauges and a deficit that varies by about 1 m between sites, no input here can replace a measured bed. Flight-day flow does not help because 19 of 23 rivers are not flattened, so the lidar already sees part of the bed and the hidden depth depends on local pool shape, not on the day's flow. Per the declaration: the bed needs a measured source at each site (a survey, a bridge plan, bathymetric lidar). Without one, the honest product is a range: about 1 m of unknown bed, times about 0.3 m of stage per m of bed (G36), is about plus or minus 0.3 m of stage.

## River: downstream control, with the bed deficit held in (11 Dec, 3:30 PM ET)

Rows from the river thread (FloodSim luostt 4110d39, `c2/downstream/downstream.csv`, 10 fast-loop DEV rivers). Script `physics/sweep38/river_downstream.py`. The G3 error is first regressed on the graded bed deficit (0.40 m of error per m of deficit; spread of the error 0.54 m, 0.31 m left). The eight downstream terms are then screened against what is left.

**Nothing is named.** Best are slope break (-0.50) and distance to the high point (-0.47), family p 0.75 and 0.79; at 10 rivers a term needs about 0.77. The river thread also found no sill: the bed never rises more than 0.12 m above its gauge level within 1 km. **My downstream-control lead of 10 Dec is dropped.** What is left after the bed: Alabama -0.45 m and California -0.60 m (both too low, both with estimated beds whose 0.3 m uncertainty moves them only 0.12 m), West Virginia +0.33, New Hampshire +0.31. Next checks are inputs outside the reach: gauge position and datum at the two low sites, the flow fed in, and channel roughness after G3.

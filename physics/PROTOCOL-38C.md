# Protocol 38: the compressor's track record, and upgrades that close the gaps it shows

_File named 38C (compressor) because the heat thread's Protocol 38 took the plain number on its own branch the same day._

10 Dec 2026. Written and pushed before any upgrade below is scored. Follows Protocol 37. CPU only, spent DEV data only.
Kyle (10 Dec, 9:22 AM ET): review the results our recommendations have been getting, think through what that
means for how the compressor is set up, and improve it: machine learning, other statistics, Bayesian inference,
a directed acyclic graph if it helps.

## Part A: track record (read before building)

`physics/sweep38/leads.json` lists every compressor lead since 22 Nov that a model thread turned into a fix and
scored, with the outcome as that thread recorded it. Compiled from the threads' own notes before any Part B code
ran. Count as compiled: 5 hits, 7 misses, 3 nulls that later work agreed with, 4 pending.

What the misses share (the reason for each upgrade):

1. **Rank is not size.** Bed deficit ranked with river error at rho 0.74 and the fix removed what it named, yet
   the gain was 0.06 m against a 0.10 m bar. The compressor never said how much error a perfect fix would remove. -> V1.
2. **A marker is not a cause.** "Missed town cells", "canopy ring", "block density" marked where the fire model
   fails; changing them did not fix it. The screen cannot tell a cause from something that travels with one. -> V3.
3. **Inputs built from the measurement.** Bed deficit used the measured stage, the same number the error is made
   from. Protocol 37 removed six such inputs by eye. -> V3 leak guard and input tags.
4. **A p value is not a probability the lead is real.** p 0.03 was read as "found". -> V2.
5. **Straight lines only.** River inputs explain 27 % as lines and 72 % in any shape; nothing says which input
   or what shape. -> V4.
6. **"Too flat" may be measurement scatter.** Every contrast line carried that caveat. -> V5.
7. **Small tables cannot name anything**, and the output did not say so in numbers. -> V6.
8. **Fix results were never fed back.** Each probe is an experiment (same sites, switch on and off), stronger
   evidence than any residual pattern, and the compressor ignored it. -> V7.

## Part B: upgrades and pass rules

Planted tests in `physlib/test_causal.py`, 199 permutations where a null is used. Seeds fixed in the file.
A line that misses is reported as missed; no rule changes after scoring except by dated amendment.

| | Upgrade | Pass rule (planted data unless stated) |
|---|---|---|
| V1 | **Expected gain**: forecast the drop in typical miss if the named term were fixed, groups left out, 80 % interval by resampling groups; optional physical cap (the fix can remove at most c times the input) | Interval covers the realized gain in >= 70 % of 60 seeds. Retro (spent, labelled): from the pre-fix river table alone, the interval for the four G1 probe gauges must contain the measured 0.061 m. |
| V2 | **Bayesian inclusion**: random-intercept model averaging over input subsets (size <= 3); posterior inclusion probability (PIP) and effect with 90 % interval | Clustered noise: any PIP >= 0.5 in <= 10 % of 200 seeds. Between-group law (the U1c design, b 1.0): PIP >= 0.5 in >= 70 % of 40 seeds. Twin inputs (r 0.95): summed PIP >= 0.8 in >= 80 % of 40 seeds. |
| V3 | **Cause graph**: PC-style skeleton over inputs and error with group-aware conditional tests (conditioning sets up to 2); an input is "direct" if no set screens it off. Leak guard flags inputs that are functions of the measurement. Inputs carry tags (`uses_obs`, `context`) | Confounder (Z drives X and error): Z direct >= 80 %, X direct <= 20 % of 40 seeds. Noise: any direct edge in <= 10 % of 200 seeds. Leak: planted leak flagged >= 95 %, clean input flagged <= 5 % of 100 seeds. |
| V4 | **Which input, what shape**: left-group-out permutation importance on the boosted-tree ceiling, with a binned effect curve | Planted step in one of 8 inputs ranked first in >= 90 % of 40 seeds. Noise: top importance > 0.02 in <= 10 % of 100 seeds. |
| V5 | **Contrast bracket**: "too flat / too stretched" is called only when error-vs-model and error-vs-measurement agree in sign after allowing for stated measurement scatter | No true contrast plus measurement noise: called in <= 10 % of 200 seeds (old Bland-Altman rate recorded beside). True slope 0.7: called in >= 80 % of 40 seeds. |
| V6 | **Detectable effect**: smallest rank correlation each table could find 80 % of the time, between groups and inside groups | Formula within 0.05 of simulated 80 % power for G = 8, 23, 80. |
| V7 | **Experiment read**: paired before/after errors at the same sites; which inputs say where a fix helps (exact or 9,999-draw permutation) | Planted "helps where x is high", 10 sites: found in >= 60 % of 40 seeds. No pattern: found in <= 10 % of 200 seeds. |

## Part C: lead grade (fixed here, applied after)

Each table's top lead gets a grade from five yes/no checks:
(1) survives a group-aware test (q <= 0.05 in Protocol 37 or PIP >= 0.5);
(2) direct in the cause graph;
(3) not tagged `uses_obs` and not flagged by the leak guard;
(4) expected gain >= 10 % of the typical miss, with the 80 % interval above zero;
(5) at least 6 groups.
A = 5 of 5, B = 3 or 4, C = 2 or fewer. The grade is a way to rank leads, not a result. The same checks are
applied to the pre-fix river lead as a retro; other past leads cannot be regraded without their old tables
and are not.

Only upgrades that pass their planted lines feed the grade; a check whose upgrade missed is marked "n/a" and
the grade is out of the remaining checks.

## Part D: rerun

All 13 Protocol 37 tables through the passing upgrades (`python -m physics.sweep38.run`), one added chart
page per table and a new dashboard. No new data is read; TEST and SEALED stay untouched.

## Amendment A1 (10 Dec, before any planted test ran)

- V2 gains a serial option (`order=`): the lag-1 correlation of the null residual shrinks the effective sample.
  Extra line: AR(1) noise (0.7) in y and six inputs, any PIP >= 0.5 in <= 10 % of 100 seeds. Reported as
  `keep_serial`; if it misses, PIPs on hourly tables are shown with a warning.
- V3's marginal stage reuses the Protocol 37 screen (family-wide p <= 0.05) so both protocols mean the same by
  "strong"; conditional tests use the two-level permutation on rank residuals.
- V7 "found" means the family-wide p over all inputs is <= 0.05.
- Planted designs and seeds are in `physlib/test_causal.py` as committed with this amendment.

## Amendment A2 (10 Dec, after the first V1, V2, V5, V6, V7 scores; V3 and V4 not yet run)

First scores, reported as they came: V1 coverage 100 % (pass, intervals wide); V6 pass; V7 power 98 %, false 5 %
(pass). **V2 missed**: false 0.5 %, twins 100 %, serial false 0 %, but between-group power 28 % (bar 70 %).
**V5 missed**: false calls 14 % (bar 10 %; the old Bland-Altman check 22 %), power 100 %.

Causes and changes, made before rerunning on fresh seeds (seed bases moved by +10000 so the changes are not
tuned to the seeds that showed the miss); pass rules unchanged:
- V2 estimated the group variance once, with no inputs, so a real between-group input was charged for the very
  variance it explains. Now the variance parts are refitted for every subset and the weight uses the marginal
  likelihood, with the effective sample n / (1 + (rows per group - 1) ICC) in the penalty.
- V5 used a 5-95 % interval, nominally 10 % false and worse with 20 groups. Now 2.5-97.5 %.
If either misses again it is reported as missed and not used in the grade.

## Amendment A3 (10 Dec, after the V2 and V5 reruns)

Reruns on fresh seeds: V5 passes (false 6.5 %, power 100 %). V3 passes (true cause kept 100 %, its noisy copy
kept 2.5 %, false edges 5.5 %, leaks caught 100 %, clean input flagged 0 %; a copy of the model output itself is
wrongly flagged 23 % of the time, so `leak_check` output is a prompt to look, not a verdict).
**V2 missed again at PIP >= 0.5**: power now 88 %, but false finds 14.5 % (18 % when every input is group-level).
Reported as missed at 0.5.

Descriptive read of the same runs: at PIP >= 0.8 false finds 3.5 %, power 80 %. Because that threshold was
picked after seeing those seeds, it counts only if it holds on new ones: seeds moved by a further +10000,
same designs, rule **false <= 10 % of 200 and power >= 70 % of 40 at PIP >= 0.8**
(`results/physics/sweep38/planted_V2_confirm.json`). If it holds, "PIP >= 0.8" replaces "PIP >= 0.5" in grade
check (1) and PIPs between 0.5 and 0.8 are labelled "possible". If not, PIPs are shown for information only.

## Amendment A4 (10 Dec, after the V2 confirmation and the first V4 score)

- V2 at PIP >= 0.8 on new seeds: false 5 %, power 72.5 %. Holds. Grade check (1) uses 0.8.
- **V4 missed**: the planted step was ranked first in 97.5 %, but on pure noise the top importance exceeded
  0.02 in 90 % of seeds. A fixed cut-off was the wrong guard: trees fitted to noise still move when an input is
  scrambled. Change before rerunning on fresh seeds (base +10000), rule unchanged: importances count only when
  the model's left-group-out R2 beats all 19 group-keeping surrogate copies of the error (p <= 0.05); otherwise
  they are reported as zero ("not above chance"). If it misses again, importances and curves are left off the charts.
- `bma` returns nothing below 12 independent units (groups, or rows when ungrouped): the smallest planted design
  was 12 groups, and on the 10-gauge river table it "found" three inputs from ten numbers.

## Amendment A5 (10 Dec, after the V4 rerun)

V4 rerun on fresh seeds: false 3 %, but the planted step ranked first (and above chance) in only 55 % (bar 90 %).
**V4 missed twice and is dropped**: importances and effect curves are left off the charts and out of the run. The
Protocol 37 any-shape ceiling stays as the only "curved effect" read. The chart slot shows instead what each
table can and cannot see (V6). Final tally: V1, V2 (at 0.8), V3 graph, V3 leak guard, V5, V6, V7 kept; V4 dropped.

## Amendment A6 (10 Dec, loop cycle 1; written and pushed before any V4b score)

The gap V4 left open: no trustworthy read of **which input carries a curved effect** (river: a straight line
explains 27 % of the error, any shape 72 %; heat: the straight-line fix buys nothing). A second attempt, without
a fitted model this time.

**V4b `causal.shape_screen(y, X, groups)`.** Per input: cut it into up to 5 equal-count bins (its own values if
it has 5 or fewer) and measure how much of the error's spread sits between bins (eta squared). Done at two
levels like `scan.screen`: between groups (group means; bins = min(5, groups // 4), skipped below 8 groups) and
within groups (deviations from group means; null = shuffle within group). Each statistic is standardized
against its own shuffles and the family p is the max over every input and level. Output per input: p, family p,
level, and the binned-mean curve with counts. `gain_forecast(..., bins=k)` removes the left-group-out binned
mean instead of a straight line.

Planted design: `test_scan.table` style, 20 groups x 15 rows, 3 group-level and 5 row-level inputs, clustered
noise. Seeds from base 40000 (never used).

Pass rule, all three:
1. Planted step `y += 1.2 * (x_row2 > 0.5)`: that input ranked first with family p <= 0.05 in >= 90 % of 40 seeds.
2. Planted U `y += 0.8 * (x_row2**2 - 1)` (invisible to rank correlation): found, same rule, in >= 80 % of 40 seeds.
3. Pure clustered noise: any family p <= 0.05 in <= 10 % of 100 seeds.
Also reported, not part of the rule: the same three with a group-level input carrying the effect, and
`scan.screen`'s hit rate on the U (expected near chance; shows what V4b adds).

If it passes it joins the run and the pages (a "bent" column beside rho, with the curve drawn for the top
input). If it misses, one fix and one rerun on base 50000; a second miss drops it for good.

## Amendment A7 (10 Dec, loop cycle 2; written and pushed before any score)

Fault seen in cycle 1: on tables whose rows are neighbors in space (fire spread: 15,035 points in 4 fires), the
within-group shuffle treats every row as independent, so smooth fields "pass" with z in the hundreds.
`scan.screen` has the same weakness there. Serial tables already use the rotation null; this is the 2-D case.

**V8 `causal.blocked(y, X, groups, coords, per_group=16)`**: cut each group into about `per_group` spatial tiles
(equal-count cuts along x, then along y inside each strip), average the error and every input per tile, and
hand the tile table (group labels kept) to `scan.screen`, `shape_screen`, `bma`, `graph`. The tile is the unit
that gets shuffled. No model is fitted.

Planted design: 4 groups, each a 40 x 40 grid; the error and 5 inputs are independent smooth random fields
(Gaussian filter, sigma 3 cells, unit variance), plus a group offset on the error. Seeds from base 60000.

Pass rule, all three:
1. Fault shown: row-level `scan.screen` cries wolf (any family p <= 0.05) on > 30 % of 100 pure-noise seeds.
2. Tiled: any family p <= 0.05 on <= 10 % of 100 pure-noise seeds, for `scan.screen` and for `shape_screen`.
3. Power: planted `y += 0.5 * x0`: x0 ranked first with family p <= 0.05 by the tiled `scan.screen` in >= 70 % of 40 seeds.
Reported, not in the rule: per_group 9 and 36; a planted step found by the tiled `shape_screen`.

If it passes, every table with coordinates and more than 30 rows per group is rerun tiled and its leads are
re-graded on the tiled values. One fix and one rerun on base 70000 if it misses; a second miss drops it.

## Amendment A8 (10 Dec, after the first V8 score)

First score (`planted_V8_first.json`): the fault is confirmed (row-level check cries wolf on 100 % of pure-noise
seeds), tiled `shape_screen` false 7 %, power 82.5 %, but the tiled `scan.screen` false rate is **14 % (bar 10 %):
missed.** Cause: neighboring tiles are still alike, and shuffling tiles freely ignores that. One fix, as
allowed: the tiles of a group are numbered in raster order and the null **rotates** them (the Protocol 37
rotation null, `order=`, `shift=True`), which keeps side-by-side and up-down neighbors together except at the
seam. `blocked` now also returns that order. Rerun on base 70000, same rule. A second miss drops V8.

## Amendment A9 (10 Dec, after the V8 rerun)

Rerun on base 70000 (`planted_V82.json`): false finds now 6 % (screen) and 5 % (shape), but power fell to
62.5 % (bar 70 %). **V8 at 16 tiles per group missed twice and is dropped as written.**

Descriptive, from the same seeds: with 36 tiles per group and rotation, false 6 % / 5 % and power 95 %. That
setting was only "reported" in A7 and was picked after seeing those seeds, so it counts only as a new candidate
on unseen seeds: **V8b = `blocked(per_group=36)` + rotation**, base 80000, same three-part rule, one run, no
further fix. If it misses, tables with spatial neighbors get no within-group verdict at all (their leads are
labelled "not checkable") until a better null exists.

## Amendment A10 (10 Dec, loop cycle 4; written and pushed before any score)

Open since Protocol 37: U1c, the clustered null inside the formula search (`analyse(null_clusters=)`), held its
false rate (1 %) but found a planted group-level term only 52.5 % of the time (bar 70 %), so it stayed off by
default and 13 engine formulas carry only a side note. Suspected cause: with 39 null copies, p < 0.05 means
beating every one of them (smallest possible p is 0.025), which a real but modest term often fails by one draw.

**U1d**: same search, same clustered surrogates, **99 null copies** (p < 0.05 = top 4 of 100). Same planted
design as U1c (12 groups x 20 rows, six group-level terms, b = 1.0 for power), seeds moved from 900+s to
2900+s (unseen). Rule unchanged: clustered false <= 10 % of 100 where the row shuffle exceeds 30 %, and
clustered power >= 70 % of 40. One run. If it passes, `null_clusters` with `null_N=99` becomes the default call
for grouped tables in the model threads' `analyse` runs; if it misses, the engine's p stays descriptive and
`scan.screen` remains the only chance check for grouped tables.

## Amendment A11 (10 Dec, after the U1d score)

U1d (`planted_U1d.json`): clustered false 2 % (row shuffle 68 %), power **62.5 % (bar 70 %): missed.** More
null copies moved power from 52.5 % to 62.5 %, not enough. One run was the rule, so it stops here: the formula
search's own p stays descriptive on grouped tables and `scan.screen` / `shape_screen` remain the chance checks.

### A12 (10 Dec, 4:27 PM ET, before opening the heat afternoon table)

Heat afternoons, Zurich and Basel (c3f model, `p43_c3f_afternoon_zurich_basel.parquet`). A weather input (level, U, wdir, S, cloud, contrast_model) is named only if its day-clustered family p is at most 0.05 in both cities with the same sign, and `gain_forecast` gives at least 0.05 K in each. A site input (built, tree, water_dist) is read on per-sensor afternoon means with sensors as rows, same p rule. Anything else is reported as not found. The Melbourne table, when it arrives, gets the sea-breeze test: afternoon error on onshore-wind days (wind from 135 to 270 degrees) minus offshore days, day-clustered, named if p at most 0.05 and the difference is at least 0.3 K.

### A13 (10 Dec, about 5:00 PM ET): distance-weighted anchor, rule before scoring

Seen so far (diagnostic only, Melbourne afternoons, spent set): per-station increments on onshore afternoons are Olympic Park -1.65 K (3 km from the sensors), Essendon +0.25 and -1.08 K (two ids at one airport, 11 km), Viewbank +0.13 K (14 km). The plain median sits with the inland stations.

Anchor rule to test, fixed now: (1) stations within 1 km of each other are averaged into one first; (2) the hourly increment at a target point is the weighted median of station increments with weight exp(-d / 5 km), d = distance from station to the target point (for a network score, to each sensor). No water or wind term. L = 5 km is chosen with Melbourne in view, so Melbourne is a fit, not a test.

Pass rule (the heat thread's line): Melbourne pooled sensor-hour RMSE at least 0.05 K better than night04; on the 7 DEV cities rescored with the same rule, no city worse by more than 0.02 K. My Melbourne number below covers afternoons only (the rows I hold); the heat thread scores all hours and DEV. A real test still needs a coastal city not yet used for this (Sydney, spent, as DEV).

### A14 (10 Dec, about 5:40 PM ET): station QC before the anchor median, rule before scoring

Seen: the heat thread's station table (each station as lone anchor, 22 rows). Two stations stand far from their neighbors: Zurich LAEGEREN (afternoon bias -5.3 K against about -1.2) and Melbourne 94864 "ESSENDON" (night -2.9 K against +0.25 at the airport id 95866 on the same field; my check of the hourly file shows no clock shift, lag 0 fits best, but its nights run 3 K colder and its afternoons 1 K warmer than 95866, the behavior of a more open inland site or of stale station metadata).

Rule, fixed now: in a city with 3 or more stations, for each station take its increment minus the median increment of the other stations, averaged over the run within each of the four windows; drop the station if any window's mean departure exceeds 1.5 K in size; then the plain hourly median of what is left. Cities with 1 or 2 stations are untouched. The 1.5 K is set with these 5 cities in view, so this is a fit.

Expected drops from the table: LAEGEREN and 94864 only. Pass rule (heat thread's line): no DEV city worse by more than 0.02 K. Forecasts: Melbourne pooled gain 0.04 K (0.01 to 0.08; spent set, reported only); 7 DEV cities pooled 0.00 K (-0.01 to +0.02); about 80 % chance the rule passes. The real referee is the station-only cross-check on cities not used here.

### A15 (10 Dec, about 5:55 PM ET): station-only cross-check of anchor rules, written before any data is pulled

Why: anchor rules have been tried on 5 cities, of which 2 carry the result. This check asks a narrower question on many places at no sensor cost: given the other stations of a city, which rule best predicts a station that was left out?

Data: NOAA ISD hourly (open, `noaa-global-hourly-pds`), year 2024, local summer (June to August north of the equator; January, February, December south). Clusters: stations with a 2024 file, at least 4 within 20 km of a seed station, clusters not sharing stations, at most 10 per country, up to 60 clusters taken in order of station count. The 5 cities already seen (Bern, Ghent, Zurich, Basel, Melbourne) are left out of the score and shown apart. Temperature: quality flags 1 or 5, the report nearest each hour within 30 minutes; a station needs 60 % of hours.

Each station in turn is the target; its hourly temperature is predicted from the others by:
- R0 plain median (today's rule);
- R1 median after correcting each station to the target's height at 0.0065 K/m;
- R2 weighted median, weight exp(-d / 5 km), stations within 1 km merged (A13);
- R3 obs-only QC (drop a station whose mean departure from the others' median exceeds 1.5 K in any of the four windows), then median;
- R4 nearest station alone.

Score: RMSE of prediction minus reading, per cluster, then the mean over clusters. A rule passes if its mean change against R0 is an improvement, at least 65 % of clusters improve, and the 10th to 90th percentile of the cluster-resampled mean change excludes zero.

Forecasts: R1 passes with a small gain (0.02 to 0.10 K); R2 fails the 65 % clause; R3 changes little (within 0.03 K); R4 is worse than R0 in most clusters.

Limits known now: a station is not a street; this cannot test model-relative QC (the version that passed in the heat thread), because there is no model station here.

### A16 (11 Dec, 9:15 AM ET): input Monte Carlo on every model's current error table, rule before computing

Asked by Kyle (11 Dec, 9:02 AM ET): run the input-uncertainty step (`physlib.inputmc.input_budget`, rule 4 of `RESIDUAL-GATE.md`) on every model and report which misses are input uncertainty and which are missing physics.

What can and cannot be done on CPU today. The engines cannot be rerun thousands of times here, so each model gets a **stand-in**: the engine's own prediction at each site plus the change the engine showed when that input was changed in a paired run already done (a measured sensitivity), or, where no paired run exists, a stated physical relation. Each input line below says which. This is a first-order budget; a full engine Monte Carlo belongs to each engine thread.

Rule, fixed now, the one already in `input_budget`: draw every input from its spread 2,000 times, take the spread of the prediction at each site, and compare with the residual. **share** = mean input variance over mean squared residual. share of 0.5 or more reads "inputs first"; less reads "structure remains". Also reported: the fraction of sites whose residual lies within two input spreads, each input's part, and the same with the measurement's own error added (a second number, never the verdict). Spent (DEV) tables only.

Input spreads and where they come from:
- Lidar ground height: 10 cm RMSE per point (USGS 3DEP quality level 2, https://www.usgs.gov/3d-elevation-program/topographic-data-quality-levels-qls); 5 cm for a 2 m cell mean.
- River flow: 5 % (USGS discharge measurements rated good; fair is 8 %, https://help.waterdata.usgs.gov/codes-and-parameters/discharge-measurement-quality-code).
- Channel roughness: 25 % (assumed; a handbook-scale range, no source opened).
- Rain total from radar: 22 % (radar-only MRMS against independent 24 h gauges, mean absolute error 9.4 mm, Zhang et al. 2016 as posted at training.weather.gov; scaled to the storm total).
- Tidal datum transfer: 9.1 cm (NOAA VDatum maximum cumulative uncertainty, New York Harbor region, https://vdatum.noaa.gov/docs/est_uncertainties.html).
- High-water marks: each mark's own surveyed quality in feet (in the table).
- Hurricane start position and strength: 34.5 n mi and 11.5 kt for tropical storms seen by satellite only; 22 n mi and 8.2 kt with aircraft (Landsea and Franklin 2013, https://www.aoml.noaa.gov/hrd/Landsea/landsea-franklin-mwr13.pdf).
- Heat anchor stations: the measured effect of station choice in this project, 0.17 K per city (heat P45), and per-sensor fixed offsets as measured in Protocol 31 and 40.
- Wind tunnel: probe position 2 mm and incoming turbulence 10 % (assumed); time-averaging spread from the run's own split-half figure.
- Fire: wind speed 20 % and start point 1.6 km (the Almeda reference check); fuel moisture 2 points (assumed).
Anything marked assumed is shown as such in the result.

Forecast, before computing: "inputs first" for tidal sensors and hurricane track at 24 h; "structure remains" for street ponding, river gauges, wind, fire and heat; surge and sea level have no model run and read as the baseline's limit.

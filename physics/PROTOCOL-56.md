# Protocol 56: use the compressor on today's misses, fix where it is weak, try topology (24 Dec 2026)

Thread "Improve the compressor and use it" (Kyle 24 Dec 2026 19:57Z: the compressor is "our discovery engine"; use it
again, make it better, try topology on the residuals). Practice data only (DEV), CPU only. The compressor points at
leads; it never proves a fix. Written and pushed before any planted test below is scored.

## 1. Tables run (all DEV / practice)

- Madison WSC 2016 street poles (HeatSim EXP-159/164, spent practice): `exp164_poles.csv` (116 poles x night 01-05 CST
  and afternoon 12-17 CST, per-pole anomalies about the 10 km tile mean, measured and HeatSim local physics). Inputs made
  here, nothing fitted to temperatures: ESA WorldCover 2021 10 m shares (built, tree, grass+crop, water) within 100, 300,
  1000 m (water also 3000 m), distance to lakes > 1 km2, USGS 3DEP 1/3" elevation, terrain position (pole minus mean
  within 300 / 1000 / 2000 m), slope; position markers (x, y, distance to the Capitol) shown but not causes.
  Two residuals per window: raw miss (model minus measured) and shape miss (model times one best scale, fitted once per
  window, minus measured), so a pure size error is not read as a missing term. Groups: 7 tiles (as the heat thread)
  and, as a check, 4 km blocks.
- Wildfire size, FireSim EXP-106 (78 practice fires, 16 states): ln(model area at 48 h / real final area), inputs from the
  practice event list and EXP-107 weather inputs; satellite detection counts are built from the outcome (uses_obs).
- House floods, FloodSim EXP-526 (Ida marks, 8 NYC sites, 25 marks).
- Ice: no per-night residual rows are committed anywhere (EXP-820..825); asked for, not run.

## 2. Weak points to fix (found by running the tables above)

W1. Pre-demeaned residuals (anomalies about a group mean) have no between-group variance, but `scan.screen` still runs a
    between-group level on rank noise and pays a x2 for it. Fix: skip the between level when the group means of y carry
    under 1e-6 of its variance. Pass: on 7-group demeaned planted tables (rho 0.3 within), power rises; on nulls the
    false rate stays <= 6 % (200 seeds each). Tables with real between-group spread are unchanged (bit-identical output).
W2. `residuals.load` drops every row that misses any input, silently (Ida: 25 marks -> 19, 8 sites -> 6). Fix: keep the
    drop, but say how many rows and groups were lost (`t.dropped`, a warning). No statistics change.
W3. The gate cannot tell a wrong SIZE from a missing TERM: when the model's pattern is right but 0.5x or 2x too big, the
    raw miss correlates with everything the measurement correlates with (Madison night: 10 "leads"). New
    `physlib/size.py`:
    - `size_split(obs, pred, groups)`: one best scale with a group bootstrap 90 % interval, the share of squared miss a
      scale alone removes, and the shape miss to screen next;
    - `response_ratio(obs, pred, X, groups)`: for each input, the within-group slope of the model on the input over the
      slope of the measurement on it (1 = right size, 2 = twice too strong, < 0 = wrong sign), group bootstrap 90 %.
    Pass (planted, 200 seeds, 7 groups x 16 rows with neighbour correlation, and 30 groups x 8): with one input's model
    response k = 0.5, 2 or 3 times the truth and the others right, the planted input's interval excludes 1 in >= 80 %
    of seeds at k = 2 and 3 (and 0.5) on the 30-group set and is reported on the 7-group set; the right inputs' intervals
    hold 1 in >= 85 % of seeds; null (all right) holds 1 in >= 85 %.

## 3. Topology on the residuals (keep only if it finds what the existing tools miss)

`physlib/topo.py`: persistent homology of the residual on a k-nearest-neighbour graph of the points (0-dimensional:
blobs born at a peak and merged at a saddle, for the high and the low side), statistic = the largest persistence, null =
values shuffled inside groups on the same graph (the null `scan.structure` uses).
Planted patterns on 200 seeds each (n = 300 points in 6 groups, unit noise, amplitude stated per pattern):
P1 one compact hot spot (6 % of points, +1.2), P2 a hot and a cold spot, P3 a smooth gradient, P4 a ring; N = noise.
Existing tools compared: `scan.structure` (Moran's I), `scan.screen` and `causal.shape_screen` with x and y as inputs.
Kept if the false rate on N is <= 6 % AND on at least one of P1, P2, P4 its detection rate beats the best existing tool by
>= 20 points. Also reported: a plain local scan (largest mean over a point and its k neighbours, same null); if the
plain scan matches topology within 10 points, the simpler scan is what gets recommended.

## 4. Predictions written before running the new tools on Madison

- Night response ratios (`response_ratio`, 7 tiles): water within 1-3 km below 0 (model wrong sign) P 60 %; built share
  0.3-0.7 P 60 %. Afternoon: tree share ratio > 3 P 70 %; built 1.5-3 P 55 %.
- (Not a prediction: the first gate pass on the Madison tables, run before this protocol was written, already showed the
  night shape miss keeping water within 1-3 km and grass within 1 km, and terrain position not named. Reported as seen.)
- Topology on the Madison shape miss after the named terms: no blob beyond chance P 60 %.

## 5. Hand-off

Each lead goes to the thread that owns the model as something to test, with its gain forecast and range. A habit for
every model after every test is proposed as a change request (rules are frozen to 15 Jan 2027).

## Amendment A1 (24 Dec 2026 ~20:10Z, before any planted test)
Section 4's second bullet was first written as a prediction, but the gate had already been run on the Madison tables;
it is now marked as seen, not predicted. Nothing else had been run.

## Amendment A2 (24 Dec 2026 ~20:25Z, after the first W3 planted run, before any engine table was read with the tool)
First run (results/physics/sweep56/planted_size.json, seeds as in the script): planted inputs found 100 % at every k on
both table shapes (pass), but the right inputs' 90 % intervals held 1 in only 81-87 % of seeds on 30 groups and 77-84 %
on 7 groups (rule >= 85 %): FAIL on calibration. The plain group bootstrap is too narrow with few groups.
Change, then one re-run on NEW seeds (+500000): widen each interval about the estimate by
t(G-1, 0.95) / z(0.95) x sqrt(G / (G - 1)) (x1.05 at 30 groups, x1.27 at 7). Same pass rules. If it fails again the tool
ships with the stated coverage printed beside every interval, not hidden.

## Amendment A3 (24 Dec 2026 ~20:45Z, after a 4-seed shakedown of the planted topology script, before the scored run)
The 4-seed shakedown found 0 % detection for the topology statistic on every pattern, by construction: a hot spot that
holds its group's highest point is the blob that never dies, so "largest finite persistence" leaves it out. The statistic
is changed to the largest threshold-free cluster score (blob size^0.5 x water line^2, summed over water lines 0.1 SD
apart, on the same k-nearest-neighbour graph, hot and cold sides, family p over both). Persistence pairs stay as the
description. Scored run: 200 new seeds, rules of section 3 unchanged. The shakedown numbers are not counted.

# Findings 37: the compressor across every model, and seven compressor upgrades

10 Dec 2026. Protocol: `PROTOCOL-37.md` (rules pushed before scoring; amendments A1, A2 dated there).
Code: `physlib/scan.py`, `physics/sweep37/`. Results: `results/physics/sweep37/`. Charts: `physics/figures/p37_*.png`.
CPU only. Spent DEV data only: no TEST or SEALED value was read. Every signal below is a lead for that
model's fast loop, not a result.

## One-line answer

Thirteen error tables from six models went through one sweep. The clearest signals: the river model's
error follows the missing riverbed; street wind error sits within a few cells of walls; heat error
follows sun over wind; house-loss error follows how many houses are in the block; surge error (gauge
baseline) is mapped, not random. The sweep also found a fault in the compressor itself: on 5 of 13
tables the old chance check passed a formula (p 0.03) that a check which respects groups does not
(p 0.15 to 0.45).

Dashboard: `figures/p37_dashboard.png`. One page per table: `figures/p37_<table>.png`.

## Signals per model

"Strong" = survives a family-wide test over every input (q <= 0.05) with a null that respects groups.
"Weak" = p <= 0.05 alone, could be chance. rho = rank correlation with the error.

| Table | Readings (groups) | Typical miss | Strong signals | Weak signals | Formula named (clustered p / old p) | What is left unnamed |
|---|---|---|---|---|---|---|
| Flood: river gauges, before fix | 158 (23 gauges) | 1.7 ft, lean +1.8 ft (p 0.001) | bed deficit +0.77, hidden bed +0.71 | elevation, bridge, gauge cell | bed deficit, slope, width; spread 2.7 to 1.1 ft (0.03 / 0.03) | 96 % is a fixed offset per gauge; straight lines explain 27 %, any shape 72 % |
| Flood: river gauges, after G3 | 8 gauges | 1.7 ft, lean +1.2 ft (ns) | none | bed deficit +0.76 (p 0.04, q 0.33) | none | too few sites to name anything |
| Flood: street depth at walls | 16 marks | 1.5 ft | no inputs stored | | none | gap, see below |
| Flood: tidal street sensors | 23 sensors | 1.8 in, lean -1.9 in (p 0.001) | onset level -0.71, onset skill +0.63 (both partly built in) | floods per year | none | |
| Flood: storm surge, Sandy marks (gauge baseline) | 855 (20 gauges) | 0.91 ft | longitude +0.38, tidal river or creek, gauge distance, sound, mark uncertainty | open ocean (between gauges, -0.6), debris marks, bay | mark uncertainty, tidal river (0.42 / 0.03: NOT sure) | neighbours agree (Moran 0.34); 18 % offset per gauge; too flat (rho -0.83, partly built in) |
| Flood: sea-level rise, tide gauges | 729 (10 gauges) | 0.03 ft | none | sea level wobble -0.10 | tide range (0.45 / 0.03: NOT sure) | persists in time (lag 0.81); 32 % offset per gauge |
| Wind: street speed, tunnel cases | 545 (6 cases) | 26 %, lean +9.7 % (p 0.06) | near wall -0.38, cells to wall +0.32, lee wall -0.18, side wall | none | lee wall, near wall (0.03 / 0.03) | near wall / cells to wall explains 40 % on left-out cases; neighbours agree (Moran 0.17) |
| Heat: street air temperature | 215,520 (1,347 sensors) | 1.5 F, lean -1.3 F | all 13 (sun over wind -0.40, sun -0.34, wind +0.29 lead) | none | sun, air temperature; 2.2 to 2.0 F (0.03 / 0.03) | sun x soil moisture 11 %; 17 % offset per sensor; straight 13 % vs any shape 19 % |
| Fire: where the fire reached | 15,035 (4 fires) | 53 % of points missed, 14 % over-burned | 15 (distance from start -0.44, wind +0.32 lead); p optimistic, points are neighbours | none | five terms (0.28 / 0.03: NOT sure) | Moran 0.83; 37 % offset per fire; only 4 fires |
| Fire: houses lost per block | 2,912 (162 blocks) | 0.21 share | houses in block -0.35, buildings within 100 m -0.28, two more | 3 | night hours, fuel moisture (0.03 / 0.03) | 54 % offset per 3 km block; straight 0 % vs any shape 20 %; too flat |
| Ground: InSAR vs GPS | 34 (5 sites) | 0.035 in/yr | ring signed +0.59 | ring sd | none (un-demeaned run: 0.15 / 0.03) | |
| Hurricane track: ahead or behind | 1,876 (80 storms) | 36 mi | none | lead time, model turn, northwest drift, one more | none | persists in time (lag 0.25); 15 % offset per storm |
| Hurricane track: left or right | 1,876 (80 storms) | 33 mi | jet wind at 200 hPa +0.19 | shear, start latitude, one more | start motion (0.33 / 0.03: NOT sure) | lag 0.25; 13 % offset per storm |

## Leads, one per model

- **Flood, river.** Still the bed. After G3 the same input leads but 8 gauges cannot confirm it. The
  72 % vs 27 % gap says the bed effect is curved or gated, not a straight line: worth one BO knob.
- **Flood, surge.** Before FloodSim runs Sandy, the baseline it must beat misses by place, not at
  random: up tidal rivers and far from the gauge. Those are the marks where a model can win.
- **Flood, tidal.** The lean is 1.9 in low and tied to the onset level, which the test builds in. No
  independent signal yet.
- **Flood, sea level.** Nothing to fix from inputs; the leftover is slow drift at each gauge.
- **Wind.** Error is a near-wall effect that grows as cells to the wall shrink. Same cause as the
  step 12 finding, now from the data alone. Runs predate the 5 Dec body-force fix, so repeat after step 17.
- **Heat.** Sun over wind leads, and the sun x soil moisture product adds on left-out sensors. Agrees
  with Protocol 31's per-sensor sun response.
- **Fire, houses.** The model is too flat across blocks: dense blocks lose more than modelled. A
  block-density term is the lead. Spread: mapped structure dominates and four fires cannot name it.
- **Ground.** Error follows the signed ring (phase ramp around the reference): 34 stations, treat as weak.
- **Hurricane.** Left/right miss follows the upper jet. Nothing else survives.

## The compressor's own fault

`null_search` shuffled rows. When rows come in groups (readings per gauge, hours per sensor, points per
fire) the shuffle breaks the grouping, so any input that differs by group looks significant. On planted
pure noise with group offsets the old check cried wolf 56 % of the time (limit 10 %); in the formula
search, 76 %. Five real tables changed verdict when the null kept groups together.

## Upgrades, each tested on planted data first

| | Upgrade | Finds planted law | False finds on noise | Verdict |
|---|---|---|---|---|
| U1 | Two-level chance check (between groups, then inside groups) | 15 % at the strength the row shuffle needs (bar 80 %) | 5.5 % (old 56.5 %) | Missed its bar as written. The bar was badly posed (A2): it asked a valid test to match an invalid one. Against the valid group t-test it keeps 0.76 to 0.94 of the power. Used in the sweep, labelled. |
| U1b | Rotation check for hourly series | 88 % | 5.0 % (old 33 %) | KEPT |
| U1c | Clustered null inside the formula search (`null_clusters=`) | 52 % (bar 70 %) | 1 % (old 76 %) | Missed its power bar; off by default, reported beside the old p |
| U2 | Family-wide p and q over all inputs | 88 % | 5 % | KEPT |
| U3 | Two inputs acting together (products, gates) | 95 to 100 % | 4 to 6.5 % | KEPT |
| U4 | Leftover structure in space, time and groups | 100 % | 5 to 5.5 % | KEPT |
| U5 | Small symbolic regression (ratios, powers, steps) | 100 % | 0.5 % | KEPT |
| U6 | Any-shape ceiling (boosted trees, groups left out) | 95 % | 0 % | KEPT |
| U7 | Same role pooled across models | 78 % (bar 80 %) | 5.5 % | DROPPED; no pooled p reported |

Chart: `figures/p37_upgrades.png`. Re-run: `python -m physlib.test_scan U1 U1b U2 U3 U4 U5 U6 U7`,
`python -m physlib.test_scan_engine_null`.

## Gaps and cautions

- No table for: the nature classifier, hurricane intensity, Seattle InSAR, wind Layer 1 gusts.
- Pluvial flood has no model-vs-sensor residuals yet; the 16 wall marks carry no inputs.
- Surge is the gauge baseline, not FloodSim. Fire tables are the A32 (M3-era) build; Almeda has none.
- Wind runs predate the body-force fix.
- Fire spread p values are optimistic (neighbouring points); read the group-level lines.
- The fire-spread ceiling (0 %) and its symbolic gain (48 %) use different fold layouts over only four
  fires; neither is trustworthy alone.
- Contrast ("too flat"/"too stretched") is partly produced by scatter in the measurements.
- Everything here is spent data. A lead becomes a result only after a switch is built and scored in
  that model's fast loop.

## How to run

```
python -m physics.sweep37.run [table ...]      # results/physics/sweep37/<table>.json
python -m physics.sweep37.figures              # physics/figures/p37_*.png
```
Heat needs the rescore inputs staged from THE-COW (`~/.cache/heatsim_rescore`, `~/.cache/heatsim/forcing`);
flood tables read FloodSim branches; hurricane needs `WindSim/hurricane/out/c1_rows.pkl`.

# Protocol 44N: what the nature map's network gets wrong, named by the compressor

_File named 44N (nature) so it cannot collide with a plain 44 on another branch._

10 Dec 2026, 12:20 PM ET. Written and committed before the error table is built or any screen is run.
Kyle (10 Dec, 11:55 AM ET): "can you do some more research for improvement and check in with the compressor".
CPU only. Spent places only: the 14 never-trained-on places of nature rounds 7 and 8 that got a verdict
(Bozeman, Dallas, Jacksonville, Madison, Pittsburgh, Spokane; Las Cruces, Yuma, Lake Havasu, Champaign,
Sioux Falls, Flagstaff, Coeur d'Alene, Kalispell). West Lafayette is left out (broken near-infrared band).
South Lake Tahoe and Los Alamos stay unopened.

## What is known going in

Round 8 (climate-home-inspection `data/derived/PHL-POC-001/nature/round2/PASS-RULES.md`): the network alone
(round-7 three-seed vote) missed the tree bar at 6 of 8 hard places; every miss was tree against low plants.
Round 9 moved heights to lidar, so the network's own height sense now matters only where there is no lidar.
This protocol asks what the misses travel with, so a no-lidar fix has a target.

## Table

One row per 150 m block (250 x 250 cells of 0.6 m), grouped by place. Prediction = round-7 vote, network alone.
Reference = label recipe v5 (lidar height + NDVI). Outcomes:

- `miss` = 1 - tree IoU inside the block (blocks where reference or predicted tree covers >= 2 % of cells). MAIN.
- `omit` = share of reference tree cells not called tree; `commit` = share of called-tree cells that are not tree.
- `signed` = predicted minus reference tree cover, points of block area.

Inputs come in three tagged families (`physlib/nature_terms.py`):

- PHOTO (knowable with no lidar, so usable by a fix): brightness, dark share, NDVI level and spread of plant
  cells, near-infrared texture, plant share.
- SCENE (built from the lidar reference, diagnosis only, never a fix input): tree/low/shrub/roof share, tree
  height mean and p90, short-tree share (4 to 8 m), crown edge density, tree-to-grass NDVI and brightness gaps,
  share of crown edge that borders low plants.
- GEOMETRY and PLACE: sun elevation and azimuth estimated from the photo itself (cast shadows of lidar heights;
  NAIP carries a date but no time), cast-shadow share, expected tree shadow length h / tan(elevation), share of
  tree cells whose shadow lands on open ground; latitude, day of year, lidar leaf-off flag, lidar-to-photo gap in
  years, lidar density, distance to the nearest training place, colour distance of the photo from the training
  photos' band statistics.

`omit`, `commit`, `signed` and `miss` are never inputs to each other (leak rule of Protocol 38C).

## Rule, fixed now

A term is a LEAD only if all three hold for `miss`: `scan.screen` group-aware family p <= 0.05; `causal.graph`
keeps it direct; `causal.gain_forecast` (places left out) removes >= 10 % of the typical miss. Otherwise the
compressor "names nothing" for that term and that is the reported result. Place-level terms can only pass at
the between-place level (14 groups). SCENE terms can be leads for diagnosis but cannot be fix inputs.
`scan.ceiling` is reported for PHOTO + GEOMETRY + PLACE terms alone: how much of the miss anything knowable
without lidar could explain.

## Sandbox

If a lead passes, its cheapest fix is tried on spent DEV places only, with a one-line pass rule appended here
(dated) before scoring. No fresh place is opened by this protocol.

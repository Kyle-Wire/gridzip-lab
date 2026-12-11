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

## Amendment A1 (10 Dec 2026, 1:05 PM ET): what the screen showed, and the sandbox rule, written before the sandbox runs

Seen so far (results/physics/nature44/): every block-level term passes the within-place family test (2,046 rows),
so p values rank nothing; sizes decide. `gain_forecast` is built for errors centred on zero and is not meaningful
for `miss` (always positive), so its numbers are not used; left-place-out explained share (`scan.ceiling`) is the
size measure instead: PHOTO terms 12 %, everything knowable without lidar 21 %, with SCENE terms 68 %.
BMA keeps crown edge, tree share and near-infrared texture. Decomposition: crown size and top height explain
31 % of the between-place spread in tree recall; the rest is a place effect (Champaign, Kalispell, Sioux Falls,
Yuma find fewer trees at every crown size). That place effect ranks with one term, near-infrared texture of
plant cells (rho +0.69, single p 0.009, family p 0.19 over 32 terms, 14 places). By the rule fixed above that is
NOT a lead from the table alone (family p > 0.05). It is cheap to test directly, which is stronger than any
table pattern (Protocol 38C, V7), so it goes to the sandbox as a hypothesis: soft, low-contrast photos make the
network miss whole crowns.

Sandbox (round-7 vote unchanged, inference only, one 2,048-cell window per place, spent places only):

- SOFTEN: Gaussian blur of all four bands at the three sharpest passing places (Spokane, Flagstaff, Dallas),
  to texture 14 and 11. Cause confirmed if tree recall falls by >= 0.10 at texture 11 at >= 2 of 3 places.
- SHARPEN: unsharp mask (sigma 1.5 cells) at the four softest places (Champaign, Kalispell, Yuma, Sioux Falls),
  to texture 16 and 19. Fix passes the fast loop if tree IoU rises by >= 0.05 at >= 3 of 4 with none lower.
- Both = cause and a free fix. Soften only = cause is real but must be fixed in training (blur augmentation,
  next step, needs a training run). Neither = hypothesis dropped, and the place effect stays unnamed.

## Amendment A2 (10 Dec 2026, 1:40 PM ET): sandbox 1 so far, and the rule for sandbox 2, written before it trains

Sandbox 1 (5 of 7 places in): softening to texture 11 cut tree recall by 0.73 at Spokane and 0.24 at Flagstaff
(Dallas still running); sharpening lowered tree IoU at Champaign and Kalispell. So the network leans on fine
detail and breaks when it changes in either direction, and no inference-time filter fixes it. A content-free
sharpness ratio (detail finer than 1 cell over detail finer than 4) does NOT separate the failing places
(Champaign 0.10, Kalispell 0.08, but passing Madison 0.08, Bozeman 0.10), so "those photos are blurrier" is not
shown; what is shown is fragility to fine-detail statistics.

Sandbox 2 (training, spent places only): the round-7 recipe at 3,000 steps, seed 0, 44 training places, twice:
as is (`p44_base`) and with sharpness variation per training sample (`p44_mtf`: Gaussian blur up to 2 cells or
unsharp mask up to 1.5, on 70 % of samples; `cls_fast.py --mtf`, off = unchanged). Both scored single-model
with flips on the same 2,048-cell window of each of the 14 spent places.

Pass (fast loop): mean tree IoU over the 14 places up by >= 0.03, with at most 3 places lower by more than 0.02,
AND the recall lost when Spokane and Flagstaff are softened to texture 11 is at most half of the base model's
loss. A pass earns a full three-seed 6,000-step retrain and then the two unopened conifer places as its exam;
it is not itself evidence on fresh places.

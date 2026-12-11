# Findings 44N: what the nature map's network gets wrong

10 Dec 2026. Protocol: `PROTOCOL-44N.md` (rule and both sandbox rules were committed before each was scored).
Network = nature round-7 three-seed vote, no lidar help. Data = the 14 never-trained-on places of rounds 7 and 8,
all spent. Code `physics/nature44/`, terms `physlib/nature_terms.py`, numbers `results/physics/nature44/`.
Figure: `physics/figures/p44n_compressor_check.png`.

## Verdict by the fixed rule

**The compressor names one cause and fails to name a second.**

1. NAMED (scene, diagnosis only): **small, short, sparse crowns.** Left-place-out, terms knowable from the
   photo explain 12 % of the block tree miss, all no-lidar terms 21 %, and adding what the trees are like 68 %
   (straight lines do as well as boosted trees, gap 0.004). Bayesian inclusion keeps crown edge density, tree
   share and near-infrared texture (PIP 1.0 each, 14 places). Tree patches under 25 m2 are found 6 to 51 % of
   the time at every place, passing ones included; patches over 1,600 m2 about 90 % at passing places.
   The crown size x height mix alone predicts each place's recall with rho 0.67 (p 0.009) and explains 31 % of
   the between-place spread. Yuma and Lake Havasu fail mostly for this (14 to 24 % of their tree cells sit in
   patches under 25 m2, against 2 to 5 % elsewhere).
2. NOT NAMED: **the place effect.** Champaign (-0.32), Kalispell (-0.22), Sioux Falls (-0.14), Yuma (-0.13)
   find fewer trees at every crown size than the mix predicts. The only term near it is near-infrared texture
   of plant cells (rho +0.69, single p 0.009, family p 0.19 over 32 terms). Family p > 0.05, so by the rule: no
   lead. With 14 places only a rank link of about 0.74 can be told from chance (`causal.mde`).

Ruled out along the way: photo-to-lidar misregistration (best shift is 0 cells at 12 of 14 places, gain
<= 0.01 at the others); the 4 m tree cut-off (score barely moves with cells of 2.5 to 5.5 m set aside, or with
the cut at 2, 3 or 6 m); sun elevation and azimuth (recovered from each photo's own cast shadows, 28 to 63
degrees; rho 0.13); photo date, lidar leaf-off, lidar-to-photo gap, distance to the nearest training place and
colour distance from the training photos (all family p near 1).

`causal.gain_forecast` is not usable on an always-positive miss such as 1 - IoU (it measures the drop in
median |y| after removing a centred line, which is about zero by construction). Left-group-out explained share
was used as the size measure instead. Worth a `floor=` option in a later compressor pass.

## Sandbox 1 (A1): filters at run time. Cause half PASS, fix half FAIL

| Place | as flown | texture 14 | texture 11 |
|---|---|---|---|
| Spokane (blurred) recall | 0.88 | 0.34 | 0.15 |
| Flagstaff (blurred) recall | 0.86 | 0.73 | 0.62 |
| Dallas (blurred) recall | 0.88 | 0.65 | 0.30 |

| Place | as flown IoU | texture 16 | texture 19 |
|---|---|---|---|
| Champaign (sharpened) | 0.434 | 0.409 | 0.363 |
| Kalispell (sharpened) | 0.477 | 0.439 | 0.356 |
| Yuma (sharpened) | 0.387 | 0.391 | 0.358 |
| Sioux Falls (sharpened) | 0.487 | 0.512 | 0.500 |

Soften: recall fell by 0.73, 0.24, 0.58 (rule: >= 0.10 at 2 of 3): the network does read trees from fine
detail. Sharpen: +0.03 at one place, lower at three (rule: +0.05 at 3 of 4): no run-time fix.
Living cover moved by at most 3 points under every filter.
A content-free sharpness ratio does not separate failing from passing places, so "the failing photos are
blurrier" was never shown; only the fragility was.

## Sandbox 2 (A2): sharpness variation in training. FAIL

Round-7 recipe, 3,000 steps, seed 0, with and without `--mtf`, single model with flips, same 2,048-cell
window at each of the 14 places.

| | base | with sharpness variation |
|---|---|---|
| Mean tree IoU, 14 places | 0.575 | 0.550 |
| Places lower by more than 0.02 / higher by more than 0.02 | | 8 / 0 |
| Mean recall / precision | 0.730 / 0.740 | 0.735 / 0.711 |
| Recall lost when blurred to texture 11: Spokane, Flagstaff | 0.565, 0.294 | 0.000, 0.009 |
| Living cover, mean absolute gap to lidar (points) | 1.73 | 1.00 |

The second condition passes (blur no longer costs trees) and the first fails (rule: +0.03 mean IoU; got
-0.024). Reading: making the network indifferent to sharpness does not help the weak places, so sharpness
fragility is real but is NOT what holds Champaign, Kalispell, Sioux Falls and Yuma back. The texture link in
the table was a marker (smooth-looking vegetation: crops, irrigated turf, sparse desert trees), not a cause.
This is the "marker is not a cause" pattern of Protocol 38C, caught in a 40-minute sandbox instead of a
three-seed retrain. `--mtf` stays in `cls_fast.py`, off by default, for its robustness and living-cover result
(not a tree-map fix).

## What this means for the build

- The current design (round 9: lidar for heights, network for alive) does not depend on any of this. Living
  cover held within 3 points through blur, sharpening and both retrains.
- For places with no lidar, the network cannot be patched into telling small trees from low plants with
  filters or augmentation. What others do for this job (read 10 Dec, sources opened): regress height in
  metres or height bins rather than hard classes; condition on day of year, climate, elevation and ecoregion;
  sample training cells by land-cover stratum with grass and shrub oversampled about 4x; train on millions of
  NAIP and lidar pairs (22 million in the 2025 continental model, mean error 0.9 m). Ours has 44 places and
  none of those. That is a new training programme, not a fix, and belongs after launch unless Kyle wants
  no-lidar heights sooner.
- Cheap next candidates that follow from cause 1, not yet tried: a height-regression head scored on small
  crowns (crown-size-weighted loss), and oversampling training patches by small-crown share.

## Score for the compressor's own record (Protocol 38C, V7)

Lead "soft photos cause the place effect": table said suggestive (family p 0.19, grade C); experiment said
marker. Correctly withheld by the family rule. Add to `physics/sweep38/experiments.json` when that file is
next rebuilt.

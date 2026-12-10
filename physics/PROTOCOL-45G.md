# Protocol 45G: what generative-AI training recipes mean for SPARC emulators (rollout terms + three sandboxes)

10 Dec 2026, 2:45 PM ET. Thread "Map generative AI techniques onto our world models". Written before any run below.

Kyle (10 Dec) asked how seven ideas from image and video generation (new view prediction, a multimodal autoregressive
diffusion transformer, from-scratch pretraining, bidirectional diffusion, teacher forcing, diffusion forcing, modality
forcing) could help SPARC's emulators and the long-range hazard world model, and whether the nature classifier could
set model inputs straight from a picture. The seven names are the vocabulary of World Labs' Atlas paper
(arXiv 2612.12474, opened 10 Dec) and its references. Research only; fast-loop sandboxes (project rule 10), CPU, minutes.

## What is being tested

Three of the seven are recipes for one problem: **a model that steps forward in time is trained on true past states but
run on its own past outputs** (the "exposure" or distribution-shift problem; Brandstetter et al. 2022, arXiv 2202.03376;
Self Forcing, arXiv 2506.08009). For a deterministic emulator the three become:

| generative name | emulator form here | code name |
|---|---|---|
| teacher forcing | one-step fit, clean true inputs | `TF` |
| diffusion forcing | one-step fit, inputs carry random noise of a random level per sample, target = true next state | `NOISE` |
| self forcing / rollout training | fit on the model's own outputs (pushforward: no gradient through earlier steps) | `PUSH` |

## Sandbox S1: do the recipes matter, and for which physics?

Two toy worlds, same emulator family (shared local stencil, random tanh features + ridge; numpy only), same data budget.
- **W (weather-like, chaotic):** Lorenz-96, 40 sites, F = 8, emulator step 0.05 (about 6 h in Lorenz's analogy).
- **F (flood-like, dissipative, conserving):** 1-D local-inertial shallow water (Bates et al. 2010 form) over random bumpy
  ground, a design-storm pulse, free outfall. Emulator step 10 s, rollout 1 h. Extra arm `FLUX`: the emulator predicts
  the water crossing each cell face, so volume is conserved by construction.

Settings (noise level, pushforward rounds) are picked on DEV starts; scores are on separate TEST starts, 5 seeds.

Pass rules (one line each, fixed now):
- S1-W: a recipe "helps" if its median valid time (lead where RMSE first passes 0.5 x climate sd) is >= 10 % longer
  than TF's on TEST, or it cuts the share of 2,000-step rollouts that blow up (|x| > 50) by half.
- S1-F: a recipe "helps" if it cuts TEST depth RMSE at 1 h by >= 20 % vs TF. Also reported: volume error at 1 h.
- Expectation written before running: the recipes help on W; on F they help less than the `FLUX` form does.

## Sandbox S2: rollout terms for the compressor

New domain terms `physlib/rollout_terms.py`: how an emulator's error grows with lead time. Each growth law points at a
different fix (steady drift = a bias, fix the mean or conserve; square-root = independent step errors, average or
ensemble; exponential = the model's own errors feed back, train on rollouts or noise; saturating = it has forgotten the
start, nothing to fix by training recipe). Checks:
- Planted: 4 laws x 20 seeds of synthetic error-vs-lead tables; rule: right law named >= 80 %, pure noise named <= 10 %.
- S1 tables: which law the compressor names for each recipe's error curve.
- Real table, already spent (DEV-grade, not a new look): WindSim `hurricane/out/f_test_2023_2024_2025_r8_errors.csv`
  (our r8 track error at 24-120 h beside NHC's official and consensus). Question: is our error growth the same law as
  NHC's, and is there an excess that grows with lead (a rollout problem) or a constant offset (a start problem)?
  Also on record from WindSim PROTOCOL.md line 625: rollout length 1/4/8/12 gave 72 h error 268/234/224/232 km
  (2018-19), so SPARC has already run "teacher forcing vs rollout training" once; this is restated, not re-run.

## Sandbox S3: what can a picture set, and how much does each input matter to the flood answer?

FloodSim CPU solver (read from ~/FloodSim at main 6a0a3ba, not edited) on the 16-lot synthetic street of
`benchmarks/emulator/street.mjs`, 10-yr 1-h storm. Reading = the report's own: 90th-percentile max depth in the 2 m ring
around each house. Baseline = true inputs. Each arm corrupts one input the way its source would:
- `cover`: 15 % of 4 m patches of yard read as paved and the reverse (the nature map agrees with lidar labels 75-90 %).
- `roof`: every house outline off by 1 m (roof class is the map's weak one, IoU 0.32-0.47 at two exam places).
- `elev_lidar`: ground + smooth noise, sd 0.10 m, 8 m correlation (3DEP QL2 vertical accuracy class).
- `elev_image`: same with sd 0.50 m (kinder than the 0.89 m canopy-height error of the best open NAIP height model).
- `elev_smooth`: ground smoothed to 10 m (no lidar, national 10 m DEM).
- `leaders`: roof water sent to the sewer instead of the yard (not visible from above).
Three seeds for random arms. Rule: an input "matters" if it moves the ring depth by >= 1 in (2.5 cm) RMS over lots.
Expectation written before running: cover and roof stay under 1 in; every elevation arm and leaders exceed it.

## What is not tested here
Diffusion sampling itself, transformers, novel-view models and from-scratch pretraining at scale are reviewed from
sources in the write-up, not run: each needs GPU days and is parked until flood passes (Kyle, 3 and 8 Dec).

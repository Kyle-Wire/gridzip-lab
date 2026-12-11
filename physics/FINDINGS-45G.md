# Findings 45G: generative training recipes, rollout terms, and what a picture can set

10 Dec 2026. Protocol: `PROTOCOL-45G.md` (pushed before the runs). Code `physics/rollout45/`, terms
`physlib/rollout_terms.py`, results `results/physics/rollout45/`. Plain write-up with charts: project files
`generative-techniques/GENERATIVE-TECHNIQUES.md` (library, Research bets).

## S1: training recipes on two toy worlds (5 seeds, TEST starts)

| world | arm | result | rule |
|---|---|---|---|
| W, Lorenz-96 | TF | valid time 0.70 (14 steps), 55 % of 2,000-step runs blow up | baseline |
| W | NOISE | 0.71 (+1 %), 35 % blow up | FAIL (needs +10 % or half the blow-ups) |
| W | PUSH | 0.75 (+7 %), 35 % blow up | FAIL |
| F, 1-D flood | TF | depth RMSE at 1 h 0.65 m (seeds 0.16-0.98) on a toy with 0.04 m peaks; volume +1,590 % | baseline |
| F | NOISE | 0.015 m (-98 %), volume error 24 % | PASS |
| F | PUSH | 0.60 m (-8 %) | FAIL |
| F | FLUX | 0.090 m (-86 %), holds 106 % more water than the truth at 1 h (drains too slowly) | PASS |

Expectation written beforehand was wrong twice: nothing passed on W, and on F the noise recipe beat the conserving
form. Reading: a teacher-forced emulator has never seen a slightly wrong water surface, so its first errors grow on
themselves; noise in training shows it such states. Pushforward with 1-3 rounds could not catch an error that grows
this fast. Limits: random-feature ridge emulators, one-step RMSE 0.18 (5 % of climate sd) on W, so sizes are not
transferable; only the ordering is.

## S2: rollout terms

Planted (20 seeds each, AR(1) noise along each start): none 20/20 silent (rule <= 10 % false: PASS); drift 18/20;
saturate 20/20; walk 15/20 (4 read as saturate); feedback 9/20 (11 read as accel). Rule ">= 80 % right" FAILS for walk
and feedback. Post hoc, not a rule: in four coarse classes (none / steady / slowing = walk or saturate / speeding up =
accel or feedback) every law lands in its class >= 90 %. Use the classes; do not quote a fitted τ as a doubling time.

S1 curves: F-TF and F-PUSH named `feedback` (τ about 86 steps); F-NOISE, F-FLUX and all three W arms named `saturate`.

Real table (WindSim `hurricane/out/f_test_2023_2024_2025_r8_errors.csv`, 3,679 forecast-leads with all three present,
already spent): our r8, NHC official and the TVCN consensus are each named `accel` with coefficients 1.11, 1.10 and
1.11 km per (6 h step)²; the difference r8 minus official is named nothing (constant 23.6 km; means by lead 14, 22, 38,
32, 16 km). The gap to NHC is a level, not a growth: a start problem. Consistent with WindSim's own record that
rollout 8 -> 12 bought nothing and with cycle 1's tracker-floor finding.

## S3: flood reading vs wrong inputs (FloodSim main 6a0a3ba, CPU, 16-lot street, 10-yr 1-h)

Baseline ring depth 1.3-6.1 in. RMS change over 16 lots (worst lot), inches. Rule: "matters" at >= 1 in RMS.

| arm | RMS (seeds) | worst lot | matters? |
|---|---|---|---|
| cover (15 % of 4 m patches flipped) | 0.06, 0.10, 0.09 | 0.24 | no |
| roof (outlines off 1 m) | 0.25 | 0.83 | no |
| leaders (roof water to sewer) | 0.10 | 0.14 | no |
| elev_smooth (10 m) | 0.98 | 2.24 | no, by 0.02 in |
| elev_lidar (sd 0.10 m) | 1.27, 1.59, 1.92 | 5.69 | yes |
| elev_image (sd 0.50 m) | 5.85, 7.34, 6.77 | 25.9 | yes |

Expectation: cover and roof under the line (held); every elevation arm and leaders over it (leaders wrong at 0.1 in;
elev_smooth 0.98 in, just under). Caveat on `elev_lidar`: 0.10 m is the QL2 absolute bound applied as relative error
with 8 m correlation, harsher than real lidar's yard-to-yard repeatability. One street, one storm.

## What this says
- For a future time-stepping emulator, noise-trained inputs are the first recipe to try; check the error-vs-lead law
  with `ROLLOUT_TERMS` before and after.
- The hurricane model needs no more rollout work.
- A picture-reading network is good enough for cover inputs; it is not the limit on the flood answer. Ground height is.

## S4 (amendment A1): real networks stepping FloodSim's own output
48 random 48 m lots run in FloodSim's CPU solver (`s4_gen.mjs`; 2 to 100-yr 60-min storms, 90 min, 30 s frames; true
peak depth averages 0.050 m = 2.0 in over cells that pond). Train 36, DEV 4 (noise level only), TEST 8. Small CNN
(`s4_train.py`), 3 seeds. Depth RMSE over wet cells, metres, TEST:

| arm | 90 min, seeds 0/1/2 | vs TF | peak map (median) | volume error at 90 min (median) | rule (>= 20 % lower in all 3) |
|---|---|---|---|---|---|
| predict no water | 0.0587 | | 0.0606 | 100 % | |
| TF | 0.0516, 0.0446, 0.0507 | | 0.0513 | 64 % | baseline |
| PUSH (k = 4) | 0.0461, 0.0498, 0.0543 | -11, +12, +7 % | 0.0523 | 56 % | FAIL |
| NOISE | 0.0371, 0.0347, 0.0382 | -28, -22, -25 % | 0.0427 | 58 % | PASS |
| FLUX | 0.0534, 0.0497, 0.0526 | +4, +12, +4 % | 0.0551 | 82 % (one seed 684 %) | FAIL |
| FLUX+NOISE | 0.0494, 0.0484, 0.0550 | -4, +9, +8 % | 0.0497 | 69 % | FAIL |

Expectation (NOISE and FLUX+NOISE help; PUSH helps too): right on NOISE, wrong on the other two.

Read it with these in mind:
- **Every network is poor.** The best one (NOISE, 1.4 in at 90 min) is only about a third better than predicting no
  water at all (2.3 in), on puddles that average 2 in. This is a recipe comparison, not an emulator.
- Departures from A1 as written, all made for CPU time before any TEST score was read: network 32 channels (not the
  size first planned), 2,500 steps, batch 8, two noise levels (0.15, 0.5). The DEV choice of noise level is unstable
  (seed 2 picked 0.5, seeds 0 and 1 picked 0.15) because DEV is 4 lots.
- The flow-form arm did not conserve better here: its limiter stops a cell giving more water than it has, but rain,
  infiltration and outflow enter through a learned sink, so the books are no tighter than the plain network's. S1's
  flow-form win came from an exact flux form; this one is not exact. One FLUX seed blew up during the rain.
- No ROLLOUT_TERMS read was made on these curves: the rain stops at 60 min, so the error-vs-lead curve mixes forcing
  with rollout growth and the growth terms do not apply cleanly.

## S5 (amendment A1): modality forcing on the nature map
Two networks from the nature code (UNet2, 16 channels), same 10 training places, 3,000 steps, 1 seed (`s5_modality.py`).
PHOTO sees the photo only. MF also gets the lidar height layer and a flag, and in training the layer is clean, hidden
or degraded a third of the time each. Scored on the central 1,536 px window of six already-spent hard places. Tree IoU:

| reading | Yuma | Lake Havasu | Champaign | Sioux Falls | Coeur d'Alene | Kalispell | mean |
|---|---|---|---|---|---|---|---|
| PHOTO | 0.34 | 0.33 | 0.12 | 0.47 | 0.37 | 0.40 | 0.342 |
| MF, lidar hidden | 0.21 | 0.09 | 0.21 | 0.33 | 0.28 | 0.07 | 0.198 |
| MF, clean lidar | 0.77 | 0.71 | 0.70 | 0.85 | 0.82 | 0.86 | 0.784 |
| MF, old + coarse lidar | 0.36 | 0.10 | 0.18 | 0.34 | 0.47 | 0.29 | 0.289 |
| round 9 rule, old + coarse lidar | 0.31 | 0.12 | 0.16 | 0.28 | 0.48 | 0.51 | 0.309 |
| MF / rule, coarse only | | | | | | | 0.276 / 0.325 |
| MF / rule, old only | | | | | | | 0.450 / 0.569 |

- Rule 1 (MF with lidar hidden within 0.02 of PHOTO): **FAIL**, 0.144 lower.
- Rule 2 (MF beats PHOTO and the round 9 rule on degraded lidar at >= 5 of 6 places): **FAIL**, 2 of 6.
- "MF, clean lidar" is not a result: the reference labels are built from that same lidar.

Why, most likely (not tested): the height layer nearly is the label, so the network takes that shortcut and learns
less from the photo; with on/off hiding it only sees a photo-only problem on a third of its steps. The paper's version
uses a graded noise level per input and far more training. Limits: 1 seed, a small short run (the PHOTO arm itself
scores 0.34 here; the round 7 net with 44 places did better), degraded lidar is simulated (blur 3 to 10 m, 5 to 30 %
of area swapped to missing or phantom crowns). Round 9's design (network says alive, lidar gives heights) stands.

## What A1 changes
- Noise-trained inputs keep their place as the first recipe for any time-stepping emulator (S1 and S4 agree).
- Flow form only helps when it is exact (S1), not as a learned approximation (S4).
- Modality forcing drops from first to "not shown": the cheap form does not work on the nature map. A fair retry is a
  training programme (graded noise per input, more places, more steps), which belongs after launch.

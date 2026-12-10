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

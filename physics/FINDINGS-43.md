# Findings 43: tuning the measured-sea anchor with BO + compressor (10 Dec 2026)

Protocol: `PROTOCOL-43.md` (rules and amendment A1 written before each step). Loop: `BO-LOOP.md`.
Scripts: `physics/sealevel/p43_tune.py` (round 1), `p43_round2.py` (round 2, and `--pin=N,s` for a fixed setting).
Results: `results/physics/sealevel_p43.json`, `sealevel_p43_round2.json`, `sealevel_p43_test.json`.
Chart: `physics/figures/p43_sealevel.png` (panel 4).

| step | set | result | verdict |
|---|---|---|---|
| As built (5-year window, full scenario carry) | DEV, 10 gauges, 155 hindcasts | H 0.0182 m (plain NOAA curve 0.0284 m) | baseline |
| Round 1: BO over window N and carry c, 12 runs | DEV | best N = 4, c = 1.13, H 0.0158 m (gain 0.0024 m, rule 0.003) | no change |
| Compressor at round 1's best | DEV | `anchor_high` selected (coef −0.62, null p 0.05), did not transfer across gauges | a lead, not a switch |
| Round 2: BO over N and pull-to-trend s, 16 runs | DEV | BO best N = 11, s = 0.5 (0.0121 m); grid best N = 11, s = 0.1 (0.0112 m) | |
| Leave-one-gauge-out adopt rule | DEV | H 0.0144 m, gain 0.0038 m (rule 0.003) | adopt N = 11; s not built (worth 0.0001 m) |
| Compressor at the pin and as built | DEV | nothing named (null p 1.0) | stop adding switches |
| Planted nodal swing (tool check, as amended) | DEV | `nodal_cycle` named | tool works |
| Held-out check of the pin | TEST, 12 gauges, 165 hindcasts, one look | H(11) 0.0192 m, H(5) 0.0175 m, plain curve 0.0178 m | **11 years withdrawn, window stays 5** |

## What it says
- **Nothing is missing from the short forecast that these gauges can show.** After tuning, no term is named.
- **The tuned gain was noise.** A 4 mm improvement, found by tuning on 10 gauges and confirmed by leave-one-gauge-out,
  reversed on 12 new gauges. The DEV table over N is bumpy at the ±3 mm level; that was the warning.
- **On typical gauges the measured-sea anchor is no better than NOAA's curve five years out** (TEST 0.0175 vs
  0.0178 m). Its value is at gauges where the curve sits far from the measured sea (Galveston, Grand Isle, Honolulu).
- **About the loop itself:** BO's 12 runs missed the N = 11 dip that a 165-point grid showed; with millisecond
  evaluations a grid is the better tool, and BO earns its keep only when a run costs minutes or more. The compressor's
  round-1 lead (`anchor_high`) depended on the knob setting it was read at (named at N = 4, c = 1.13; not at N = 5,
  c = 1): BO-LOOP's point that the residual must be read at the tuned setting cuts both ways. A leave-one-group-out
  check on DEV is not a substitute for the TEST look.
- First planted check failed for a plain reason (the plant cancelled the real effect); replaced and disclosed in A1.

DEV and TEST gauges for the FloodSim sea-level loop are now both spent.

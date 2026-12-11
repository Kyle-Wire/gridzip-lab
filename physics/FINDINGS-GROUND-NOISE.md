# Ground noise units check (11 Dec 2026)

Answers recommendation 1 of the compressor's input budget (PR 59, `physics/sweep38/input_budget.py`, ground row).
Script `physics/ground_noise_units.py`, table `results/physics/ground_noise_units.json`, chart
`physics/figures/ground_noise_units.png`. Spent DEV sites only; nothing here is a look.

**It is a units mix-up.** `radar_noise` and `gnss_noise` in `ground_triage26/27` are the robust scatter of one
date's reading about a line plus annual fit, in **mm per date** (mean 6.9 mm radar, 2.6 mm GPS). PR 59 drew them
as rate sigmas in mm/yr. Turned into a rate uncertainty from each station's own InSAR-minus-GPS series:

| sigma used | expected RMS miss (5 sites, 34 st.) | share of the real 2.37 | with Seattle (45 st., real 2.79) |
|---|---|---|---|
| PR 59 (per-date scatter as mm/yr) | 7.19 | 1.00 | 7.83 |
| white (dates independent) | 0.64 | 0.07 | 0.68 |
| AR(1) (correlated dates) | 0.75 | 0.10 | 0.78 |
| yearly block bootstrap | 0.63 | 0.07 | 0.85 |

So the verdict flips from "inputs first" to **structure remains**: noise accounts for about a tenth of the miss.
The excess sits in five known stations: NETP (extensometer, A6 says not a rate station), P426 and KTBW (Kitsap
bridged region, the unwrapping lead), OK05 and OK07 (Pawnee, the VA1 flip). Without them the RMS miss is 1.29 mm/yr
against 0.79 from noise (68 % inside 2 sigma), a modest excess that fits site-wide reference error, representativeness
(a 100 m radar median against one antenna) and flicker noise not fully caught by AR(1).

Consequences for PR 59's other ground recommendations:
- "GPS can't confirm us below about 2.5 mm/yr" does not hold: the rate noise of InSAR minus GPS is about 0.8 mm/yr.
  2.4-2.8 mm/yr is how far we actually miss, not a floor set by GPS.
- Buyer-facing uncertainty should be calibrated on the measured miss (about 2.5-3 mm/yr overall, ~1.3 away from
  bridged/extensometer/Pawnee cases), not on per-date scatter.
- "Don't tune against these 34 stations" still holds, for the usual reason (DEV overfitting), not because the gap is
  inside noise. Fixes go through sandbox cases first (rule 10).
- A noise-relative pass rule can be written for the NEXT TEST look as a protocol amendment before it runs; it cannot
  change the Seattle verdict.
Not covered: flicker-noise rate sigmas (G3 MLE fails at 60 % gaps), so the noise column may be low by up to ~1.5x;
even then noise explains under a quarter of the miss.

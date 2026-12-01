# Findings 21: does HeatSim need WindSim's street wind? (protocol 21)

1 December 2026. Protocol: `PROTOCOL-21.md` (written before the runs). HeatSim 0.7.0 is frozen and was not changed.
Scripts: `physics/heatwind/` (s1_pet.py, s2_canyon.py, s3_compressor.py, figures.py, diagram.py). New compressor
terms: `physlib.terms.HEAT_WIND` (domain `heat_wind`). Figures: `physics/figures/heatwind/`. Numbers:
`results/physics/s1_pet.json`, `s2_canyon.json`, `s3_heatwind_compressor.json`. All CPU.

## In short

- HeatSim already moves air: one ERA5 wind per hour carries each 300 m cell's heat downwind (the plume) and sets how
  fast streets, walls, roofs and trees hand heat to the air. What it does not have is the street layout: the in-street
  wind follows a depth rule (H/W), and the 2 m street layer uses one wind, max(0.4 x U10, 0.5 m/s), for every sidewalk.
- **Air temperature: no wind fault found.** On 1,094 street sensors in 13 networks (spent data, diagnosis only),
  wind x site terms explain 0.6 % of the leftover street-to-street error, and the best one (a downwind-plume term,
  0.025 K per km) fails the New York hold-out. Measured and modelled street spreads both about double from windy
  (>= 6 m/s) to calm (< 1 m/s) hours; the model carries 0.40-0.53 of the measured contrast at every wind speed. The
  missing contrast is real but not wind-shaped.
- **Sandbox S2 (HeatSim's own canopy, one cell):** scaling only the in-street wind from 0.5x to 2x moves street air
  by at most 0.21 K (under the 0.45 K sensor noise floor): rule S2 not met. If the street's exchange with the air above
  scales too, the same range moves it 1.8-2.0 K at 3 PM and 0.7-0.8 K at night. So if wind is ever coupled into air
  temperature it has to enter at roof level (vertical exchange), not as the street wind.
- **PET is where wind matters.** Sandbox S1 on the South Street block, 29 July 2025: WindSim's 1 m street wind is a
  median 0.15-0.20 of the 10 m wind (HeatSim assumes 0.40). Swapping it in moves PET by a median +2.5 K at 11 AM and
  3 PM (10th-90th pct -0.2 to +5.1 K) and +1.5 K at 7 PM; 15-18 % of open pixels change PET class. Rule S1 is met by
  its first clause (median >= 1 K), not its second (class change >= 20 %). With WindSim's 1.3x street excess removed
  it is +2.7 K. **But with HeatSim's own 0.5 m/s floor it is +0.4 K.** Most of the effect is the question "how still
  is still air on a hot sidewalk", which no data we hold answers (no radiant/PET measurement has been read).

## S1 numbers (3 PM EDT, median over 5 directions, 6,398 open pixels in the common footprint)
| wind used | wind p10/50/90 (m/s) | dPET p10/50/90 (K) | class change |
|---|---|---|---|
| HeatSim rule | 0.59 everywhere | 0 | 0 |
| WindSim, floor 0.1 | 0.10 / 0.20 / 0.62 | -0.2 / +2.4 / +5.0 | 15 % |
| WindSim / 1.3 | 0.10 / 0.15 / 0.48 | +0.7 / +2.7 / +5.2 | 15 % |
| WindSim, floor 0.5 | 0.50 / 0.50 / 0.63 | -0.2 / +0.4 / +0.7 | 3 % |
Single directions agree within 0.2 K of the median map. WindSim runs are 2 m LBM-LES screening runs (unconverged;
pass AIJ A, fail B-D); the ratio is taken in the first cell (1 m), below the AIJ evaluation height.

## S3 table (all networks pooled, every 3rd hour, n = 499,701)
| 10 m wind | n | measured spread K | model spread K | measured per modelled |
|---|---|---|---|---|
| < 1 | 60k | 1.36 | 0.56 | 0.40 |
| 1-2 | 168k | 1.24 | 0.49 | 0.45 |
| 2-3 | 145k | 1.18 | 0.40 | 0.53 |
| 3-4 | 84k | 1.21 | 0.39 | 0.44 |
| 4-6 | 38k | 0.97 | 0.36 | 0.46 |
| >= 6 | 5k | 0.70 | 0.28 | 0.42 |
Error sd after each sensor's own mean: 1.056 K; controls only 1.041; controls + all wind terms 1.038. Winner
md + md_night + down + down_calm; transfers to 11 of 12 left-out networks, not New York.

Limits: one wind per city-hour (no per-sensor wind exists), so only wind x site terms can be tested; no street
geometry for the FAIRUrbTemp sites; air temperature only (no PET measurement); every dataset is spent.

## What this feeds
Air temperature: leave as is. PET street layer: a one-way couple (WindSim ratio library x ERA5 U10, per hour by
direction) changes a house's PET by about 2-3 K on calm hot afternoons, but it should not ship until (a) a
still-air floor is set from a measurement (ASU MaRTy or similar, unread, clean) and (b) WindSim passes its street
gate. Full two-way coupling (heat making its own breeze) is not justified by anything found here.

## S4 (post hoc, added the same day): could street-level wind explain the missing street-to-street spread?

Kyle (1 Dec): "I feel like that matters for the air temp." S3 tested only how the error changes with the city's wind.
S4 asks if particular streets behave differently in calm air (`physics/heatwind/s4_shelter.py`,
`results/physics/s4_heatwind_shelter.json`). New York only (the one network with site geometry), 421-423 sensors,
spent data. Per sensor: error in calm hours (10 m wind < 2 m/s) minus error in windy hours (>= 4 m/s).

| | calm-minus-windy sd | same with wind shuffled | held-out R^2 from site geometry |
|---|---|---|---|
| night | 0.32 K | 0.09 K | 0.27 |
| day | 0.44 K | 0.14 K | 0.07 |
| all hours | 0.34 K | 0.11 K | 0.13 |

There is a wind-specific signature: some streets are warmer than modelled in calm air, more than in wind, by about
three times what chance gives. At night street geometry (building and paved cover, trees, enclosure) predicts a
quarter of it on unseen sensors. That is what poor ventilation would do, so the answer to "does wind matter for air
temperature" is a small yes. Two limits: it is about 0.3 K against a missing spread of about 1 K (the static part,
sd 0.44 K at night and 0.79 K by day, is larger and not wind-specific), and calm nights are clear nights, so part of
it may be radiation from enclosed streets rather than ventilation. Next: repeat with ERA5 cloud held fixed (the
forcing cache on THE-COW has it), and on a clean network with geometry.

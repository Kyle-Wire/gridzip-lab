# Protocol 50H: sub-grid setting or flat physics? (HeatSim/EXP-2026-009)

Written 16 Dec 2026 after Findings 49H and before any 300 m cover value is read. T0 (static inputs, no model run).
Spent DEV data only. Nothing here changes the model.

## Question
Findings 49H (post hoc): observed night street-minus-anchor contrast rises +0.43 K per 10 points of sensor built50, the
model (c3f) only +0.21 K; the city residual (obs - model) follows sensor built50 (rho 0.58). Two readings:
- **R, sub-grid representativeness**: the model is read on a 300 m cell; street sensors sit on spots more built than
  their cell, so the cell value misses their local warmth, more so in denser networks.
- **P, flat physics**: the model's night heat island is too weak per unit built cover even at its own scale.

## Inputs
ESA WorldCover 2021 v200 10 m (AWS), same reader as 49H. Per sensor: built50 (disk, r 50 m) and built300 (square,
300 m side, centred on the sensor: a stand-in for the HeatSim cell, whose true edges are not centred; stated limit).
sub = built50 - built300. City means over each network's sensors (11 cities, positions as 49H; Amsterdam flagged).

## Predictions and pass rule (fixed now)
- **R1**: city-mean sub > 0 in >= 8 of 11 cities (sensors sit on more built spots than their surroundings). Our lean: yes.
- **R2** (decides): Spearman rho(city residual obs - model, city-mean sub) >= 0.6 -> reading R supported.
  If R2 < 0.3 and rho(city residual, city-mean built300) >= 0.6 -> reading P supported. Otherwise undecided.
  Our lean: undecided (rho 0.3-0.6); n = 11 has ~58 % power at rho 0.6 (49H planted check).
- **W (within city, the stronger test)**: 7 c3f DEV cities, per-sensor mean night (0-5 h local) residual from the
  c3f sensor-hour table (model - obs, K), ~510 sensors, group = city. physlib.residuals.gate on inputs sub, built300,
  tree50 (none built from the measurement). R predicts a LEAD on sub with negative rho (model too cool where the
  sensor is more built than its cell). Our lean: no lead (Protocol 40 found per-sensor offsets do not follow the site;
  best held-out gain 8 %).
- Gain forecast written now: if R holds, a sub-grid read-out at the observed slope would cut the 11-city night
  residual RMS (0.59 K) by at most ~30 %, capped by the spread R2 leaves unexplained.

## What follows
R supported -> next step is a sub-grid read-out candidate behind a switch (sandbox first). P supported -> Stage 3
research on night heat-island strength vs built cover. Undecided -> stop this line until a fresh network adds rows.

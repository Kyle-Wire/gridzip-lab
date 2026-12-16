# Protocol 51H: urban-warmed anchors or missing city-scale heat? (HeatSim/EXP-2026-010)

Written 16 Dec 2026 after Findings 50H, before any 3 km cover value is read. T0 (static inputs, no model run). Spent
DEV data only. Nothing here changes the model.

## Question
The city night residual (observed minus model street-minus-anchor contrast) ranks with built cover between cities
(rho 0.66) while within cities the sign flips. Which city-level factor is it?
- **H-A, urban-warmed anchors**: anchors sitting inside the city's warmth read warm at night, which shrinks the observed
  contrast; the model's open-site node feels no city, so its contrast stays larger. Predicts rho(residual, anchor
  built3km) <= -0.6.
- **H-C, city-scale heat**: dense networks sit deep in big built areas whose accumulated night heat a 300 m local
  response misses. Predicts rho(residual, network built3km) >= 0.6.

## Inputs
ESA WorldCover 2021 10 m (AWS), built (class 50) fraction in a 3 km disk around (i) each A14 anchor (city mean) and
(ii) the network centroid (mean sensor position). Anchor-to-centroid distance (km) reported, not scored.
11 cities as Findings 49H/50H; residual = exp008_cities.csv resid (fixed by EXP-007).

## Pass rule (fixed now)
- H-A supported if rho(resid, anchor_b3k) <= -0.6 and |rho(resid, net_b3k)| < 0.6. H-C supported if rho(resid, net_b3k)
  >= 0.6 and rho(resid, anchor_b3k) > -0.6. Both or neither = undecided. Permutation p (20,000) for each, one-sided.
- Our lean (weak): H-A, because Berlin (Tegel) and Birmingham anchors sit at the urban edge, and those two cities carry
  most of the negative residual. n = 11 has ~58 % power at rho 0.6: an undecided verdict is weak evidence.
- Gain forecast written now: if H-A holds, choosing rural anchors (or an urban-anchor flag) would cut the 11-city night
  residual RMS (0.59 K) by about a third, mostly in Berlin and Birmingham.

## What follows
H-A -> anchor choice rule (inputs, the standard's "station choice first"), checked against EXP-005/007 before any
switch. H-C -> Stage 3 research on city-scale heat (lateral transport, fetch). Undecided -> park until fresh networks.

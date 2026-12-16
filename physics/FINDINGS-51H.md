# Findings 51H: urban-warmed anchors or missing city-scale heat? (HeatSim/EXP-2026-010)

Run 16 Dec 2026 in the cloud (CPU, ~3 min). Protocol 51H (6b8e32e) fixed the rule first. Spent DEV data only.
Table results/physics/heatc3/exp010_cities.csv; chart 09-exp010-anchor-or-city.png in project files heat-model-cycle2/.

- **Undecided: neither hypothesis has support.** rho(residual, anchor built3km) = -0.08 (p 0.41; needed <= -0.6);
  rho(residual, network-centre built3km) = -0.02 (needed >= 0.6). Without Amsterdam -0.35 / -0.18. Anchor distance to
  the network centre does not rank the residual either (rho 0.04). Our weak lean (H-A) was wrong: Tegel (29 %) and the
  Birmingham pair (25 %) are no more urban than Zurich's anchors (27 %), and Basel's anchors are the most urban (43 %)
  with a positive residual.
- The EXP-009 association with sensor-cell built cover survives leave-one-city-out (rho 0.62-0.82), so it is not one
  city. But with the within-city sign flip and no 3 km or anchor signal, no cover index tested this cycle (50 m, 300 m,
  3 km; sensor, anchor, difference) gives a mechanism.
- **Cycle reading (EXP-008 to 010):** the city spread in night contrast is not explained by WorldCover settings of
  sensors or anchors. Berlin is a green network; Birmingham and Biel/Basel are network-level offsets of opposite sign.
  Inputs first still points at the networks themselves: mounting height, shield and siting class from the FAIRUrbTemp
  metadata (on THE-COW), which no test here has read. Proposed next as EXP-2026-011.

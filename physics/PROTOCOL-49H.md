# Protocol 49H: do sensor settings explain the city spread in night contrast? (HeatSim/EXP-2026-008)

Written 16 Dec 2026 before any cover value is read for the four EXP-007 cities. T0 (static inputs, no model run).
Spent DEV data only (FAIRUrbTemp networks, ISD anchors): nothing here is a skill score.

## Question
EXP-007 (Findings 48H) found observed night street-minus-anchor contrast from -0.38 K (Berlin) to +2.32 K (Basel)
across 11 cities, while the model spans only 0.35-1.70 K (r 0.77, slope 0.36). Reading (a): the networks put their
sensors in different settings (inputs / representativeness). Reading (b): the model's night heat island does not scale
enough with built form (physics). This protocol tests (a) with outside data only.

## Inputs (outside data, no temperatures)
- ESA WorldCover 2021 v200 10 m (CC BY 4.0, public AWS bucket): built (class 50) and tree (class 10) fraction within
  50 m of each point. Same reader logic as Protocol 40, re-written here.
- Sensor positions: FAIRUrbTemp site headers (CC BY 4.0). Anchor positions: ISD listing (EXP-007 TPI table), using the
  anchors EXP-007 kept (A14) per city.
- Per city: dB = mean sensor built50 - mean anchor built50; dT = same for tree50.
- Outcome (already fixed by EXP-007, not re-read): observed night contrast per city (FINDINGS-48H / EXP-007 JSON).

## Pass rule (copied from the EXP-2026-008 proposal, HeatSim PR 21)
- **P1**: Spearman rho(dB, observed night contrast) >= 0.6 over the 11 cities.
- **P2**: Berlin and Birmingham are both in the bottom 3 cities for sensor built50.
- PASS = P1 and P2. rho < 0.3 = FAIL and the physics reading (b) moves up. Between = undecided (report, no change).
- Group = city (one row each). Chance check: exact-enumeration-free permutation of the city rows (20,000 draws),
  one-sided p for rho. Planted check: synthetic contrast = beta * dB + noise with the observed residual spread, beta
  set so the true rho is 0.6; report how often rho >= 0.6 is recovered (power) at n = 11.
- Secondary (report only, not part of the verdict): dT; model contrast vs dB; residual (obs - model contrast) vs dB.
- Known limit, fixed now: Amsterdam positions are given to 0.01 deg in the source (~1 km), so its built50 is noise;
  the verdict is also reported without Amsterdam, but the rule above uses all 11.

## What a pass means
Score and represent the model at sensor scale (an inputs question), not a physics change. A fail moves reading (b) to
Stage 3 research. No model change follows from this protocol either way.

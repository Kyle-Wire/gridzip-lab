# Findings 50H: sub-grid setting or flat night physics? (HeatSim/EXP-2026-009)

Run 16 Dec 2026 in the cloud (CPU, ~12 min). Protocol 50H (93dafd0) fixed the predictions first. Spent DEV data only.
Tables: results/physics/heatc3/exp009_*.csv (exp009_within.csv has a physlib residual sidecar), chart
08-exp009-subgrid-or-physics.png in project files heat-model-cycle2/.

- **R1 PASS as forecast:** sensors sit on more built spots than their 300 m box in 9 of 11 cities, but only by +2 to
  +7 points (Berlin -5, Ghent -3).
- **R2 FAIL; rule reads P.** rho(city residual obs - model, sub) = 0.20 (p 0.27): the sub-grid excess explains nothing.
  The residual follows the 300 m built cover itself: rho 0.66 (p 0.015; 0.62 without Amsterdam). At cell scale the
  observed night contrast rises +0.47 K per 10 points of built cover across cities, the model +0.25 K.
- **W as forecast: no lead on sub** (within city rho 0.09, fam p 0.21; planted power 1.0, so a moderate effect would
  have shown). But built300 is real within cities and has the OPPOSITE sign: inside a city, more-built cells read too
  WARM in the model (per-sensor night residual model - obs vs built300, rho +0.29, fam p 0.002; gain below the bar,
  so not a lead).
- **Reading.** Between cities the model is too flat in built cover; within cities it is, if anything, too steep. A
  single "night heat island too weak per unit built cover" physics term cannot do both. The between-city slope is a
  city-level factor that happens to rank with built cover: candidates are (A) where the anchor sits in the city's own
  warmth (an urban-warmed anchor shrinks the observed contrast; the model's open-site node feels no city), or (C)
  city-scale heat build-up (fetch) that a 300 m local response does not carry. EXP-2026-010 (Protocol 51H) tests both.

# Protocol 21: does HeatSim need WindSim's street wind? (heat x wind coupling)

Written 1 December 2026, before the sandbox below was run. Kyle asked (1 Dec, thread "Check how heat model handles
moving air"): "Air moves. That's the whole point of the heat sim ... If we are already doing that, awesome. If
not, we gotta." HeatSim is frozen at 0.7.0; nothing here changes it. CPU only.

## What HeatSim does with wind today (read from HeatSim 0.7.0 source, 86ee080)

- 300 m grid (`canopy.py`): one ERA5 10 m wind per hour for the whole domain. It (a) carries each cell's heat and
  vapour downwind (semi-Lagrangian slab, with the plume picked up along the path), (b) sets the turbulent exchange
  between surfaces, canyon air and the slab (log law + Louis stability, Kusaka in-canyon wind
  `Ucan = Utop exp(-0.386 H/W)`, Rowley facet conductance `11.8 + 4.2 U`), (c) sets pedestrian wind `U_ped` per
  cell for PET (`comfort.py`). So wind already moves heat between neighbourhoods and ventilates each cell, but the
  in-cell wind follows only H/W, not the real street layout or direction.
- 2 m street layer (`street.py`): one wind for the whole scene, `max(0.4 x U10, 0.5 m/s)`. All street-to-street
  contrast in PET is radiative.

## Questions and rules (fixed now)

S1 PET (one-way, wind -> PET). On the South Street block, 29 July 2025 at 11:00, 15:00, 19:00 EDT (HeatSim 0.7.0
street file, staged from THE-COW), recompute PET at every open 2 m pixel with the wind replaced by WindSim's LBM
2 m ratio map x U10 (U10 = file wind / 0.4). Three ratio maps: as run, divided by 1.30 (WindSim's known street
excess on AIJ Case C), and the per-pixel median over the available directions. Tmrt, air temperature and humidity
are left as they are.
- Rule S1: coupling "changes results for a house" for PET if, at 15:00, the median |dPET| over open pixels is
  >= 1.0 K, or >= 20 % of open pixels change PET class (VDI 3787 classes, 6 K wide above 23 C).
- Expectation written before running: median |dPET| 1-3 K, larger in sun and in calm streets; sheltered pixels
  (ratio < 0.1) warmer by several K.

S2 street air (one-way, wind -> canyon exchange). HeatSim's own CanopyModel, one "standard" cell (sandbox
harness), standard day, U10 = 1.5 and 3 m/s, transport off, 3 days spin-up. Scale the in-canyon wind by f in
{0.25, 0.5, 0.75, 1, 1.5, 2} (by shifting the aspect ratio used only in the Ucan line after init, so geometry,
albedo and sky view stay the same). Read pedestrian air temperature at 15:00 and 05:00.
- Rule S2: coupling changes street air enough to matter if dTa between f = 0.5 and f = 2 exceeds the sensor
  noise floor of 0.45 K (rms static difference of NYC sensor pairs 0-100 m apart, HeatSim
  validation/results/sensor_pair_noise_floor.json).
- Expectation: under 0.5 K by day (canyon air is tied to the slab), larger at night.

S3 compressor on measured street errors: only if per-sensor HeatSim residuals with wind can be found on THE-COW
(read-only search). Terms: U10, wind direction relative to street axis, H/W, U10 x H/W, calm-hour flag, plume
fetch (upwind built fraction). All named data are SPENT; this is a diagnosis, not a test. If nothing is found, S3
is reported as not run.

## Decision this feeds
Leave as is / one-way coupling (WindSim ratio library -> HeatSim street wind) / full two-way coupling (heat ->
buoyancy -> wind). Each with its cost.

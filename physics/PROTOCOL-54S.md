# Protocol 54S: residual gate on FloodNet tide onsets vs the 1 m spill level (FloodSim/EXP-2026-616)

Written 16 Dec 2026 before the residual table exists (sea-level rise thread, cycle 6). Diagnostic only; nothing here
changes FloodSim or proves a physical fix.

- Table: FloodSim `benchmarks/slr/northeast/results/exp616-residuals.csv` + `.meta.json` (physlib-residual-table/1),
  bucket DEV. y = S − z0 (m, model minus observed): S = 1 m connected spill level at the sensor's street low point,
  z0 = the tidal thread's DEV onset level at the named gauge. Groups = neighbourhood (sensors sharing a drain network
  and gauge). One row per sensor, csi ≥ 0.4 set (14) plus the csi < 0.4 rows flagged (gated separately only if ≥ 8 groups).
- Inputs (none built from the measurement except as marked): bathtub gap (S − z_low, m), ground z_low, distance to
  tidal water (m), behind-spill flag, gauge (coded), distance to the named gauge (km), sensor offset above low point
  (in, from FloodNet metadata), csi (uses_obs: built from the flood record, shown only).
- Gate: `physlib.residuals.gate`, n_perm 999, default bar (10 % of the typical miss). Report the planted power: with
  ~5-8 groups it will likely be low, and then "not found" is weak evidence and says so.
- Pass rule for a lead: as RESIDUAL-GATE.md. Forecast written by the engine thread before any fix: if the bathtub gap
  is a lead, a drain-path class (onset = ground, not spill, where storm drains reach tidal water) is forecast to cut the
  median |y| from the screen's value to the bathtub baseline's value; scored after.

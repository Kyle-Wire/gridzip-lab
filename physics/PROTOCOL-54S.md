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

## Result (16 Dec 2026, after the table existed; appended)
Primary 14 (6 NTA groups): typical miss 0.23 m, bar 0.023 m. No lead. bath_gap ρ 0.81 (fam p 0.75), behind ρ 0.83 (0.71),
distance to water ρ −0.81 (0.17); planted power 0.33: this table would miss a moderate effect most of the time. All 23
(7 groups): no lead, planted power 0.08. Output `physics/sealevel/p54s/gate.json`. Reading: the errors split by
neighbourhood (land path at Hamilton Beach, drain path on the Rockaway bay side); with one or two groups per regime the
group-aware check cannot separate that from chance, so the engine thread tests the mechanism (mapped catch basins,
FloodSim/EXP-2026-620) instead of claiming a lead. No forecast was scored (no lead, no fix built).

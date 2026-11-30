# BR1 Houston points for the compressor (method 2, phase-linked, with the bridged labels)

These tables come from experiment BR1's second site (insar_pipeline `docs/BRIDGED_PLAN.md` A3, protocol
`review_2026-11-25/protocol_BR1_hou.yaml`, branch `bridged-components`, PR #22). The site is east Houston and the
ship channel, a public test site. Its box was drawn from public facts only: the 8 NGL stations within 25 km of the
centre and east of it, plus 0.03°. The fields are those of `../insar_lv/README.md`, and `export_hou.py` made the
tables.

**Run A** (26 Nov 2026, 17:48 to 00:20 UTC):
- Sentinel-1 descending track 143, IW1, 3 bursts a date.
- 132 dates and 390 interferograms.
- 561,198 valid cells.
- 200,000 points: every valid cell within 2 km of a station, plus a uniform random sample of the rest (seed
  20261125).

## What run A showed (recorded, not a finding of this folder)
- **Bridged cells:** 7,191 in the grid, of which 901 are valid cells (0.16%), in 2 numbered regions. None are within
  200 m of a station, so the graded version (bridged left out) and the reported version (every cell counted) are
  identical.
- **A3 stop rule:** with fewer than 1,000 bridged valid cells, B and C were not run.
- **Graded rows:**

| row | result | grade |
|---|---|---|
| rate_rmse_dd | 5.61 mm/yr (95% CI 1.22 to 8.22) | marginal |
| pair_share | 17 of 28 pairs within 5 mm/yr (61%) | fail |
| rate_bias_loo | -0.97 mm/yr | pass |
| uncertainty_calibration | 6 of 8 inside (75%) | fail |
| noise_benchmark | worst 68th percentile 9.86 mm/yr | fail |
| CHI A12 pair (NETP, TXTG) | 1.15 mm/yr difference against 2.75 tolerance | pass |

- **Where the errors are:** the largest pair errors all involve NETP, from -11.5 to +9.4 mm/yr: NETP-UHEP, -WEPD,
  -UH01, -ZHU1, -MEPD and -THSU. TXTG's pairs follow at about 7 mm/yr. The failure is not bridged ground.

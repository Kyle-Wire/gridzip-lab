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

## A6, post-hoc (30 Nov 2026, written after run A's grades were read)
**Rule:** a station whose antenna is on a borehole extensometer, by public mount metadata, is not a rate station.
This is the wording agreed on 30 Nov; the first draft said "or other deep anchor", which would have caught Pawnee's
OK07. Such a station measures the anchor, not the surface the radar sees. A station whose mount is unknown
stays. The as-fixed grades above remain the grades of record, and both versions are reported.
- **NETP: removed.** Its antenna is on the Northeast borehole extensometer. The Harris-Galveston Subsidence District
  says it "operates five CORS (ADKS, LKHU, NETP, TXEX, and P096) installed on the extensometers" (2019 AGR, Appendix
  B), and the USGS names it "Northeast 2250 CORS ARP" (SIR 2012-5211).
- **TXTG: stays.** EarthScope gives its monument as "permanent station unspecified", and HoustonNet's TxDOT
  stations are free-field or on buildings.

Protocol `validation/protocol_BR1_A6.yaml` in the project is `protocol_BR1_hou.yaml` with NETP `not_used`, and its
output is in `protocol_BR1_A6_BR1-A`. With bridged cells left out the grades are identical, because no station is
bridged.

| row | as fixed (8 stations) | A6 (7 stations, NETP out) |
|---|---|---|
| rate_rmse_dd | 5.61 mm/yr, marginal | 3.35 mm/yr (CI 0.97-5.27), pass |
| pair_share | 17/28 (61%), fail | 17/21 (81%), pass |
| rate_bias_loo | -0.97, pass | -0.30, pass |
| uncertainty_calibration | 6/8 (75%), fail | 6/7 (86%), marginal |
| noise_benchmark | 9.86, fail | 9.86, fail (no station enters it) |
| CHI A12 (NETP, TXTG) | pass | not recomputed: `br1_pair_a12.py` has no station exclusion, and A12's rule would next take TXTG and UHEP |

**The noise benchmark here is mostly movement.**
- No ground is excluded as moving: the config has no `deramp_exclude_geojson`. So all of Houston's real subsidence
  counts as error.
- At the delivered floor (temporal coherence 0.4), the 68th percentile rises with distance, from 4.1 (0.1-0.2 km) to
  9.9 mm/yr (20-50 km).
- At OPERA's 0.7 floor (reported, not graded), the bins are 1.7 to 3.6 mm/yr up to 20 km, and 6.1 only at 20-50 km.

**The same rule at the other sites:**
- **Las Vegas:** no station has a public extensometer mount. UNR1 is a "building roof" in EarthScope, and the NV*/CLV1
  stations have no EarthScope record, so their mounts are unknown. Nothing changes.
- **Pawnee:** OK02 to OK06 are "shallow foundation mast". OK07 is "deep-driven rod braced", the standard braced
  geodetic monument (about 10 m), not an extensometer. Read literally as "deep anchor", the rule would remove OK07.
  As a sensitivity run only, removing it leaves 4 testable stations: RMSE 4.98 pass, pairs 3/6 fail, bias +0.52 pass,
  calibration 3/4 fail, noise 7.75 fail. That is worse, and it is under the 5-station minimum. So the rule says
  "borehole extensometer", which keeps OK07, and nothing changes at Pawnee.

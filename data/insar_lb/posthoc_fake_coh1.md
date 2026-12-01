# REPORT ONLY, post hoc: run A's noise row without the fake coherence-1 cells

Written 1 Dec 2026, after run A was graded. **The graded noise row and the route verdict stay FAIL.** This is not a grade and not evidence for any tier.

**Cause.** MiaplPy writes temporal coherence 1.0 as a flag, not a measurement:
- for PS pixels;
- for pixels with no data (east of the IW3 swath).

The phase-linked route block-averaged that flag into the graded coherence. The fix is insar_pipeline PR #24 (branch fake-coh1).

**Flag `fake_coh1`.** A cell is flagged when both hold:
- temporal coherence ≥ 0.999;
- jump dates > 56.

A jump date is a date where the LOS step from the date before is over λ/4, counted as `export_lb.py` counts it.

56 is the 95th percentile of jump dates over the benchmark's other cells. Those are 1,414,921 cells with 0.7 ≤ coherence < 0.999, outside the mask, with a median of 28 jumps. The coherence-1 cells have a median of 64.

What gets flagged:
- 118,012 of the 118,541 coherence-1 cells in the benchmark's ground (geocoded grid);
- 8,554 of the 8,589 coherence-1 points in `br2_a_points.npz`.

The per-point flag is in `br2_a_points_fake_coh1.npz`, matched by row and col.

**Rerun.** The protocol's own call, `validation.noise_benchmark_row`, with the same settings as the graded row:
- floor 0.7;
- the Govorcin 2025 mask;
- seed 20261130;
- the same bins.

The flagged cells' coherence is set to NaN in memory. The project was not written. The same call without the flag reproduces the graded metrics exactly.

| km | pairs | p68 mm/yr (graded) | p68 mm/yr (flag removed) | reading (flag removed) |
|---|---|---|---|---|
| 0.1-0.2 | 50000 | 1.171 | 1.213 | meets |
| 0.2-0.5 | 50000 | 1.311 | 1.309 | meets |
| 0.5-1 | 50000 | 1.490 | 1.407 | meets |
| 1-2 | 50000 | 1.773 | 1.567 | meets |
| 2-5 | 50000 | 2.042 | 1.817 | meets |
| 5-10 | 50000 | 2.435 | 2.225 | meets |
| 10-20 | 37865 / 36971 | 3.326 | 3.113 | meets |
| 20-50 | 3920 / 2748 | **5.045** | 3.957 | meets |

The worst bin falls from 5.045 to 3.957 mm/yr, so the noise row would pass. The route would still fail on the CHI A12 pair: 4.12 against 1.72, graded at grading time.

Script: `posthoc_fake_coh1.py`. Output: `posthoc_fake_coh1.json`.

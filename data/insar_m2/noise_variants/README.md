# Noise-benchmark variants (reported only, nothing graded; 30 Nov 2026)

`noise_variants.py` computes these from the committed points tables (`../../insar_hou`, `../fix_rerun`,
`../../insar_lv`, `../../insar_m1`), and `noise_variants.json` holds every bin. It uses the uniform-random points
only, with pairs drawn as `validate/noise_benchmark.py` draws them: 68th percentile of |rate_a − rate_b| per distance
bin, against 5 mm/yr. Using points instead of the grid moves the figures by at most 0.3 mm/yr from the harness's grid
figures for (i) and (iii), listed below.

68th percentile (mm/yr) per bin, from 0.1-0.2 km up to 20-50 km:

| site | variant | 0.1 | 0.2 | 0.5 | 1 | 2 | 5 | 10 | 20-50 | worst |
|---|---|---|---|---|---|---|---|---|---|---|
| Houston A | i as fixed (tc ≥ 0.4) | 4.31 | 4.90 | 5.42 | 5.72 | 6.20 | 6.75 | 7.47 | 10.16 | 10.16 |
| | harness, grid (i) | 4.07 | 4.67 | 5.27 | 5.50 | 5.95 | 6.44 | 7.30 | 9.86 | 9.86 |
| | ii bridged out | 4.26 | 4.94 | 5.42 | 5.76 | 6.30 | 6.77 | 7.52 | 10.12 | 10.12 |
| | iii tc ≥ 0.7 | 1.89 | 2.07 | 2.22 | 2.22 | 2.40 | 2.89 | 3.86 | 6.54 | 6.54 |
| | harness, grid (iii) | 1.74 | 1.92 | 2.06 | 2.21 | 2.39 | 2.75 | 3.61 | 6.14 | 6.14 |
| | iv split-half | 4.76 | 5.22 | 5.57 | 5.73 | 6.01 | 6.42 | 6.81 | 7.61 | 7.61 |
| Pawnee V2-fix | i as fixed | 5.90 | 6.43 | 6.80 | 6.85 | 6.99 | 7.13 | 7.27 | 7.68 | 7.68 |
| | harness, grid (i) | 5.80 | 6.32 | 6.73 | 6.84 | 6.92 | 7.02 | 7.21 | 7.76 | 7.76 |
| | ii bridged out | 5.59 | 6.18 | 6.42 | 6.55 | 6.63 | 6.70 | 6.77 | 7.03 | 7.03 |
| | iii tc ≥ 0.7 | 3.34 | 3.69 | 3.94 | 3.98 | 4.02 | 4.20 | 4.28 | 4.48 | 4.48 |
| | harness, grid (iii) | 3.12 | 3.43 | 3.72 | 3.87 | 4.03 | 4.08 | 4.23 | 4.51 | 4.51 |
| | iv split-half | 8.36 | 9.04 | 9.42 | 9.63 | 9.83 | 10.04 | 10.31 | 10.84 | 10.84 |
| | v method-1 moving tiles out | 5.56 | 6.16 | 6.47 | 6.48 | 6.60 | 6.79 | 6.82 | 7.28 | 7.28 |
| Las Vegas A | i as fixed | 0.98 | 1.07 | 1.16 | 1.26 | 1.43 | 1.69 | 1.98 | 1.80 | 1.98 |
| | ii bridged out | 0.98 | 1.07 | 1.15 | 1.25 | 1.44 | 1.71 | 2.00 | 1.80 | 2.00 |
| | iii tc ≥ 0.7 | 0.96 | 1.04 | 1.11 | 1.22 | 1.38 | 1.63 | 1.91 | 1.73 | 1.91 |
| | iv split-half | 1.29 | 1.35 | 1.43 | 1.53 | 1.76 | 2.09 | 2.21 | 2.16 | 2.21 |

The Las Vegas project folder was deleted on 26 Nov, so it has no harness grid rows here. Its graded worst was 2.05.

**Variants:**
- **(iv) split-half:** each cell's rate over the first half of the dates minus its rate over the second half, divided
  by √2. Straight-line motion cancels; noise and any change of rate between the halves remain. Houston's halves split
  at 2023-10, Pawnee's at 2023-09 and Las Vegas's at 2023-12.
  - **Caveat:** it is not on the same scale as the full-span rate. A rate fitted over half the span carries about
    2.8× the noise from date-to-date scatter, since a line's slope error goes as span^-1.5. The difference of two such
    rates, divided by √2, keeps that 2.8×.
  - So on noise alone, split-half reads higher than (i), and it can't be held to the 5 mm/yr requirement as it
    stands. It is a check of what changes, not a fairer noise figure.
- **(v), Pawnee only:** 1 km tiles of the method-1 table, a tile counted as moving when its median rate differs from
  the scene median (-0.09 mm/yr) by more than 2 mm/yr. That marks 371 of 556 tiles, and removes half the points.
  - Method 1 had no weather correction, so its own tile-to-tile noise is above 2 mm/yr.
  - So this mask mostly removes noise-prone ground, not known movement, and it changes little (7.68 → 7.28).

**What it shows:**
- **Houston:** at tc ≥ 0.4 the short bins already sit near 4-5 mm/yr: that is low-coherence noise. The rise with
  distance to 10 mm/yr is the subsidence field.
  - At 0.7 everything up to 20 km meets 5. Only 20-50 km fails (6.1-6.5), which is the regional gradient.
  - Split-half cuts the 20-50 km bin from 10.2 to 7.6, even with the noise inflation, so a steady subsidence field
    is most of the long-bin figure.
- **Pawnee:** the bins are nearly flat with distance (5.9 to 7.7). So this is not movement; it is noise in the
  0.4-0.7 cells.
  - At 0.7 every bin meets 5 (worst 4.5).
  - Split-half is the worst variant (10.8). Most of that is expected from the caveat above: the Pawnee noise is
    large, and halving the span inflates it. It does not by itself show a change of rate.
- **Las Vegas** meets 5 in every variant.

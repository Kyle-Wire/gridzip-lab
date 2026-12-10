# Findings 26: ground cycle 1 triage over the five spent sites (Protocol 26, 6 Dec 2026)

Spent (DEV) data only; report only. Full write-up with the fix list and buckets: project files
`ground-cycle1/GROUND-CYCLE-1-TRIAGE.md`. Run: `python -m physics.ground_triage26 all`; figures `python -m physics.figures26 physics/figures`.

**Amendment (6 Dec, after a first full pass):** the first pass used each station's 200 m mean (it passed Pawnee's VA1, 5/5 and 4/5, and the compressor named nothing then either). The graded
statistic is the harness's (`station_harness_radar_mm`, median of reliable cells within the protocol radius), so the
script now uses it wherever it exists (not at San Francisco's bridged stations: 200 m mean there), and adds
`stat_gap` = |harness rate − 200 m mean rate|. The calibration rows of part 1 were not recomputed (GNSS sigmas are not
in the committed tables); they are quoted from FINDINGS-13.

## Part 1, regrade (report only; grades of record unchanged)
OPERA VA1 with the graded reading: Pawnee **fails** (0-10 km 3/5, 10-50 km 3/5, rmse 4.76); Las Vegas, Houston (A6,
NETP out), Long Beach pass; San Francisco under the bay rule passes within its SF piece (6/6) and 9/9 bridge pairs.
With the 200 m mean instead, Pawnee passes (5/5 and 4/5). **The Pawnee verdict flips on how the radar is read at a
station** (OK05 moves 2.7 mm/yr, ZHU1 2.3, TIBB 3.2 between the two readings).

## Part 2, compressor
34 stations (Pawnee 5, LV 7, Houston 8, LB 8, SF 6). Station miss r = rate(radar − GNSS) minus site (piece) median.
- 2a magnitude (10 terms + decoys, robust, bootstrap by site B 30, null N 19): nothing named (bootstrap best `mount` 0.13).
- 2b signed (`ring_signed`, `saw`): nothing named. Exploratory (not a protocol reading): without NETP, `ring_signed`
  correlates r 0.51 (within-site shuffle p 0.003), sd 1.74 → 1.50; non-robust MDL bootstrap 0.23, null p 1.0. A lead.
- Terms committed for reuse: `physlib.insar.INSAR_STATION_MAG`, `INSAR_STATION_SIGNED`.

## Part 3, operations
Seattle BR4 died 4 Dec 21:59Z: MintPy invert_network lost its dask workers (memory) one minute after the flood guard
lifted a memory hold at 20 GB available; attempt 3; never graded. Worker count and maxMemory are sized from total RAM
(insar_pipeline `core/settings.py:sized_parallelism`), not free RAM at stage start.

Figures: `physics/figures/p26_station_misses.png`, `p26_sites_today.png`, `p26_ring_lead.png`.

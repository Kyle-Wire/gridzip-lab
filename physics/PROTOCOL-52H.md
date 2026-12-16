# Protocol 52H: do network metadata explain the night network offsets? (HeatSim/EXP-2026-011)

Written 16 Dec 2026, before any metadata value is joined to a residual. T0 (static inputs, no model run). Spent DEV data
only (the 11 FAIRUrbTemp + ISD cities of Findings 48H-51H). Nothing here changes the model.

## Question
The city night residual (observed minus model street-minus-anchor contrast, K; exp010_cities.csv `resid`, fixed by
EXP-007) spans -1.13 K (Berlin) to +0.80 K (Biel). No WorldCover index explains it (49H-51H). Does the networks'
own metadata (sensor height, shield) explain it?

## Amendment A1 to the HeatSim proposal (16 Dec, before scoring)
The proposal planned to read per-sensor fields from FAIRUrbTemp Final_Metadata.zip on THE-COW. THE-COW is not reachable
from this session and figshare/zenodo are blocked from the cloud. The network-level values are instead taken from the
paper's Table 1 (data/heat_exp011/fairurbtemp_table1.csv, SOURCE.md). Consequences, fixed now:
- The city-level test runs as registered, with Table 1 heights (range -> midpoint).
- The within-city part (gate on per-sensor height) cannot run: Table 1 gives one height per network. It is deferred,
  not dropped, and is reported as "not run".
- Shield type is stated for too few networks (Ghent active, the rest passive or not stated) to rank; it is listed only.

## Pass rule (from the proposal, unchanged)
- PASS (metadata explain it): Spearman rho(height_m, resid) <= -0.6, one-sided permutation p (20,000 shuffles of city
  labels) <= 0.05, and Berlin and Birmingham both in the top 3 for height.
- FAIL: rho > -0.3 -> metadata do not explain the spread; the line parks until a fresh network adds rows.
- Between: undecided.
- Ties: Table 1 has many 3 m networks, so heights are heavily tied; Spearman with average ranks. Power is low (n = 11,
  5 distinct values); a FAIL is weak evidence about height and says nothing about per-sensor siting.
- Gain forecast (written now): if PASS, a height term in scoring would cut the 11-city night residual RMS (0.59 K) by
  about a quarter; physical cap: the near-ground night gradient in canyons is usually a few tenths of a K per metre, so
  a 2 m height spread can carry at most ~0.3-0.5 K.

## Post hoc (named now so it is not mistaken for a test)
Instrument grade (research/professional vs low-cost) will be tabulated beside the residual. We have already seen the
residuals, so any pattern there is a lead for a fresh network, not a result.

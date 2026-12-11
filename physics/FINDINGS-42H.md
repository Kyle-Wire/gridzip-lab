# Findings 42H: heat cycle 2, fix 4: the slab-lag pair at half strength PASSES the fast loop

_Renumbered 42H/43H at merge (11 Dec 2026): the compound-flood and sea-level threads also took 42 and 43. Script and result file names (p42_*, p43_*) are unchanged._

Protocol: `physics/PROTOCOL-42H.md` (pushed before running). Spent (DEV) data, CPU. HeatSim 0.7.0 frozen; the new knob
`HEATSIM_PAIR_WEIGHT` (HeatSim branch claude/project-thread-wigu4k) is read only when the pair is switched on.

## Compressor on the full-strength pair (F3a): names the pair's own correction
City-hour street error, 7 cities, HEAT_C1 + HEAT_C2 + new HEAT_PAIR terms: winner shallow mixing layer, clear night,
low sun, after rain, **pair_shift (b = +0.49)**; transfers 6 of 7, clustered p 0.05. b ~ 0.5 means the pair moves street
air about twice as far as the error says it should. Per-city slope of error on the pair's shift: Amsterdam 1.40, Basel
1.52 (the overshooting cities), Bern 0.53, Biel 0.81, Ghent 0.64, Rennes 0.73, Zurich -0.32.

## Sandbox: met
- k = 0 with both switches on is bit-identical to 0.7.0, and k = 1 to the F3a pair (Bern 2019, every output variable,
  largest difference 0.0).
- Full sandbox at k = 0.5: K1-K3 failed because the environment's weight leaked into cases that define the full pair.
  Amended `sandbox/CASES.md` (dated, before re-running): K1-K4 pin k = 1; new K5 checks the blend at k = 0.5. Re-run of
  the cycle1 group: K1, K3, K4, K5 pass; K2 fails as it does at 0.7.0 (pre-existing). Other groups: the same
  pre-existing failures as 0.7.0 (D2c, D3b).

## Fast loop at k = 0.5 (first BO try): passes (rule: >= 0.09 °F better, no window > 0.09 °F worse, >= 5 of 7 cities)
| | All hours | Night | Morning | Afternoon | Evening | Cities better |
|---|---|---|---|---|---|---|
| 0.7.0 | 3.53 °F | 2.95 | 3.85 | 4.21 | 2.94 | - |
| pair, full (F3a) | 3.16 (-0.37) | -0.04 | -0.73 | -0.62 | +0.05 | 4 of 7 |
| **pair, half (k = 0.5)** | **3.22 (-0.31)** | -0.04 | -0.55 | -0.53 | 0.00 | **5 of 7** |
Cities at half strength: Ghent -0.74, Zurich -0.52, Bern -0.45, Biel -0.38, Rennes -0.22, Amsterdam +0.01, Basel
+0.09 °F. Internal score (offsets removed, Kyle 10 Dec, never published alone): 3.12 -> 2.79 °F.
The BO's remaining tries were not run: the first try passed, and tuning k further on 7 DEV cities would fit them.

## What is left (compressor on the k = 0.5 residuals)
pair_shift is no longer named. Winner: station level (operator), **clear nights (b = -1.08: model too cold on clear
nights)**, night longwave gap, after rain, deep daytime mixing; 6 of 7, clustered p 0.05. Clear-night cooling and the
sky longwave at night are the next fast-loop lead (ERA5 longwave alone helped nights 0.14 °F in Protocol 41).

## Next
Rule 10 (b): a candidate that clearly beats the model on the fast loop goes to one intermediate exam on a modest
held-out set. Candidates: TEST-H1 (City of Sydney street sensors 2023/24, CC BY 4.0) or TEST-H2 (ISD Jul-Aug 2021, 150
US airports; stations only). Both need data prepared and ERA5 forcing pulled on THE-COW first.

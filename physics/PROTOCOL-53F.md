# Protocol 53F: forecast for the shut flap-gate fix (FloodSim/EXP-2026-708 A4)

Written 16 Dec 2026 ~18:10Z, before the A4 patch is built or run (Core cycle 7). Diagnostic only: nothing here changes
FloodSim, SWMM or a gate, and no compression number is offered as proof of physics (Model Dev Standard, Section 6).

## The residual
FloodSim's SWMM 5.2.4 (vendored) fills a conduit's outlet half from the tide when its outfall carries a SHUT flap gate.
EXP-708 table (benchmarks/core/exp708/ledger.json, a1-single.json; bucket SANDBOX; unit m; sign: model minus dead-end
control, positive = manhole stands too high): single 200 m pipe, 120 m3 of rain, stage 1.5 m: +0.490 m at J0 (0.944 vs
0.454). Group = layout (single pipe, K5, K7, K9 compound boxes); 4 groups, too few for a chance check, so this is a
mechanism case, not a lead from a table: the cause was found by reading the solver (A4 text in the ledger).

## Forecast (fixed now, scored after A4)
- Gain cap (physical limit): the fix cannot remove more than the whole stage-fill, i.e. the J0 miss of 0.490 m on the
  single pipe and the outlet-half volume (174 m3 of the 200 m pipe at stage 1.5).
- Forecast gain: >= 98 % of the 0.490 m (J0 within 0.01 m of the control) on the single pipe; on a falling tide no
  water made (out <= in + 0.5 m3). Second-order residual left: the end node's minimum surface area (1.2 m2 x end depth,
  <= ~1.5 m3, ~1 % of the inflow) and transition jumps when the gate flips.
- Planted test: the control itself (a dead-end junction) is the plant: a patch that does not reproduce the control on
  that layout cannot be claimed on the real boxes.
- Score line: forecast met if A4 (a) and (b) pass; partial if (a) passes and (b) fails; missed otherwise.

## Score (append after the A4 run)

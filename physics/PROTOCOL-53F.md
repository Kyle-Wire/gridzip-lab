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
Scored 16 Dec 2026 ~20:10Z after A4-A7 (FloodSim ledger `experiments/proposed/EXP-2026-708-flap-gate-ledger.md`):
**partial.** Single pipe: J0 0.4542 m vs control 0.4539 (100 % of the 0.490 m removed; met, after two fixes made on
that same case, so it is now a tuning case). Falling tide: 12.0 m3 in, 12.0 out, raw 0.000 % (met, A5 on). Real
network (tidal A3, startStage): best build -4.9 % vs -2.1 % off (missed); the extra error was traced to a start state
that puts sea water behind shut gates (24 of 32 gated ends), with gated ends started dry the same build reads -1.0 %
(off -17.4 %), post hoc. The second-order residual forecast (minimum end area, ~1 %) was not where the error was.

## A1 (forecast for FloodSim/EXP-2026-708 A8-A9; written in the FloodSim ledger before the A8 run, FloodSim commit
ac267e4, 16 Dec 2026 ~18:30Z; copied here with its score)
- Forecast: starting flap-gated ends dry buys the A3 gap (-17.4 % -> about -1 %) on unseen tide windows of the same
  network, with the A6 patch; capped at 0 % by construction.
- Score (16 Dec 2026 ~20:20Z, after A8 and A9): **met on real networks, missed in the sandbox.** Unseen windows -1.08 %
  and -0.003 % (vendored, same start: -10.8 and -12.0 %), TB523 replay +0.007 % (vendored -7.8 %). The sandbox's held
  tides showed the second-order term forecast above (minimum end area x end depth): a surcharged shut end held its
  1.2 m2 column unbooked, +15.5 % on K5; booking it (A7/A9) leaves +2.0 % after shaft water, against a forecast of
  ~1 %. So the original residual forecast was right in kind and about half the size.

## A2 (forecast for FloodSim/EXP-2026-708 A10; ledger commit 831d6e6, 16 Dec 2026 ~19:45Z, before any A10 build)
- Residual: A9 leaves +2.0 % (about 0.34 m3 of ~16 m3) on held tides after shaft water; the shut end holds a 1.2 m2
  column 1.2 m over its crown that a gated pipe end cannot hold.
- Forecast: capping the end's own column at the crown (slot-only head above it) brings held-tide variants W1-W4 to
  |shaft-corrected| <= 1 % (H1). Gain cap: the whole 0.34 m3 (to 0 %). If H2 (the remainder sits in J0 or the conduit's
  own integration), the gain is ~0 and the error reads ~2.3 % on the smaller inflow.
- Planted test: none possible on a 4-case mechanism set; V1/V2 (seen) are reported beside W1-W4 to show the same
  change moves seen and unseen cases alike.
- Score line: met if W1-W4 pass the ledger's A10 line; missed otherwise.
- Score (16 Dec 2026 ~20:50Z, after A10, FloodSim 5d4ffec): **missed.** W1-W4 +2.41 to +2.46 % after shaft; the gain
  was ~0 as H2 said. Follow-up FloodSim EXP-718/719: a gate-free pipe of the same size misses by itself, and on three
  unseen pipes SWMM's books loss = 0.723 x (level-pool integral minus L (a1 + a2) / 2), R2 0.999. The idea that
  travels: a solver's own storage formula can set a books floor several per cent wide on short sloped pipes, so a
  mass-balance line must be read against a no-fault control of the same geometry before a residual is called a fault.

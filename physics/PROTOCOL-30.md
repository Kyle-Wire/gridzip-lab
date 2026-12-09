# Protocol 30: does cell shape matter? Square vs hex vs aligned cells (9 Dec 2026)

Kyle (9 Dec 2026): "should we use a hexagonal spatial grid? Triangles? ... do we need to do some really quick and small
tests to see if there would be improvement?" Fast loop (project rule 10): closed sandbox cases with exact answers, CPU
only, no engine code changed. Pass rules written here before any case runs.

## Case G1: fire spread shape (FireSim)
Uniform fuel and wind, point ignition, exact answer = the ellipse with the ignition at its rear focus
(head reach R t, length-to-breadth LB). Heading swept 0 to 60 degrees in 7.5 degree steps, LB 1, 3, 6.
Methods: square cellular automaton (shortest path over 8 and 16 neighbour directions), hex cellular automaton (6 and
12 directions), FireSim's own level set (`firesim/levelset.py`, square cells). Same cell area for every grid.
Score: burned-area ratio and IoU with the exact ellipse at the time the head reaches 40 cells.
- **Pass rule (hex helps fire):** the best hex automaton's worst-heading area error at LB 3 is less than half of the
  same-reach square automaton's AND less than FireSim's level set worst-heading error. Otherwise FireSim stays square.

## Case G2: flood channel at an angle (FloodSim)
A straight rectangular channel (walls outside it), bed slope 0.01 (0.002 gives a backwater length longer than the test reach; changed before any run), Manning n 0.035, steady inflow, rotated 0, 15,
30, 45 degrees on FloodSim's CPU reference solver (`src/solver-cpu.js`, square cells), widths 2, 4, 8, 16 cells.
Exact answer = Manning normal depth for the true width. Score: depth in the middle third vs normal depth.
- **Pass rule (alignment matters):** a diagonal channel's depth error is more than 5 % worse than the aligned
  channel's at some width of 4 cells or more. If so, report the width (in cells) below which it matters and whether
  halving the cell size (the cheap fix) brings it within 5 %.

## Case G3 (if time): HeatSim lateral transport direction bias
Bilinear semi-Lagrangian advection (as `canopy.py`) of a point puff for 30 steps at a Courant number of 0.37, wind 0
to 45 degrees. Score: puff peak and spread vs the 0 degree run.
- **Pass rule (direction bias matters):** peak differs by more than 10 % between headings.

## Compressor (rule 8)
Grid-orientation terms go into `physlib/grid_terms.py` (square: cos 4θ; hex: cos 6θ; channel: |sin 2θ| / W_cells).
Each is run on the G1 and G2 errors; a term is reported only if it saves bits under the usual null (N = 19).

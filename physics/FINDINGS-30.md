# Square, hex or triangle cells? What each SPARC engine would gain (9 Dec 2026)

Kyle asked whether our models should use hexagons or triangles instead of square cells. Short answer: **shape is not the
problem in fire, wind, heat or ground, and hexagons would not fix flood's real problem either.** One finding does matter:
FloodSim runs too deep in streets and creeks that cross its grid at an angle, because building walls become staircases.
The fix for that is alignment (turn the grid to the streets, or cut-cell faces), not a new cell shape.

Fast-loop tests only (rule 10): closed sandbox cases with exact answers, CPU, no engine code changed. Pass rules were
written first in gridzip-lab `physics/PROTOCOL-30.md`. Code and numbers: gridzip-lab `physics/gridshape/`,
`results/physics/gridshape_*`, terms in `physlib/grid_terms.py`.

![verdict](gridshape/figures/verdict.png)

## What each engine uses today

| Engine | Grid | Notes |
|---|---|---|
| FloodSim | square finite volume (HLLC, MUSCL), 1 m; subgrid mode on coarser cells with 1 m tables | a cell that is more than half building is a wall cell |
| FireSim | square level set (Roe/LLF, ENO2) | the shortest-path automaton was already rejected for direction errors (finding F1) |
| WindSim | LBM D3Q19 on cubes; RANS on an OpenFOAM blockMesh + snappyHexMesh mesh | the RANS mesh is already unstructured near buildings |
| HeatSim | square 300 m grid, wind transport by semi-Lagrangian bilinear interpolation | |
| Ground / reports | InSAR in radar geometry, geocoded to square rasters; report maps are rasters | |

## What the literature says (sources opened)

- **Fire:** square cellular models draw "unnaturally angular" fires (Ball and Guertin 1992); Trunfio 2004 found a hex
  lattice avoids the square's spurious symmetries (both via Sullivan's review, [arXiv 0706.4130](https://arxiv.org/pdf/0706.4130)).
  That is about *cellular automata*. FireSim is a level set, which does not move fire along fixed directions.
- **Flood:** HEC-RAS guidance says aligning cell faces along channels is "one of the most effective ways to improve
  conveyance accuracy" because aligned faces "reduce numerical diffusion of momentum across the channel"
  ([ras-commander](https://ras-commander.readthedocs.io/en/latest/user-guide/flowline-refinement-regions/)). A Platte River
  study found a 5 m triangle mesh matched a 5 m square grid's ground accuracy with ~20 % fewer cells, and calls triangles
  better for braided channels and islands, squares fine for engineered channels ([Frontiers 2015](https://www.frontiersin.org/articles/10.3389/feart.2015.00074/pdf)).
- **Wind (LBM):** D3Q19 is 4th-order isotropic, which is what isothermal Navier-Stokes needs; higher order only matters for
  thermal or Burnett-level physics ([arXiv 0709.1464](https://arxiv.org/pdf/0709.1464)). There is no space-filling 3D hexagonal
  lattice to switch to; cubes are the standard.
- **Storage and aggregation:** Uber chose hexagons for H3 because every neighbour is the same distance away and moving
  points jump cells less, but hexes don't nest exactly (a child is only roughly inside its parent) and 12 pentagons remain
  ([Uber H3](https://www.uber.com/us/en/blog/h3/)).

## Test G1: fire shape (FAIL for hex, as a switch)

Point fire, uniform wind, exact ellipse. Rule: the best hex automaton must halve the same-reach square automaton's
worst error and beat FireSim's level set. It did neither.

![fire shapes](gridshape/figures/g1-fire-shapes.png)
![fire by direction](gridshape/figures/g1-fire-by-direction.png)

- At length-to-breadth 3 the automata burn 22-80 % of the true area; hex with 6 neighbours is the worst (a hexagon is a
  poorer circle than an octagon). Hex with 12 neighbours is the most even across directions (spread 4 points vs 12) but still 36-40 % short.
- FireSim's level set is 7-10 % over at length-to-breadth 3 and 18-34 % over at 6, at 60 cells to the head.
- The compressor (new grid terms) names **resolution** for the level set: error ∝ 1 / (cells across the flank), sd 0.086 to
  0.043, null p 0.05. Lattice-angle terms did not pay. Halving the cells halves the error at every angle:

![fire resolution](gridshape/figures/g1-fire-resolution.png)

There is a smaller off-axis bump (worst at 15°, about twice the aligned error). That is a lead for FireSim's scheme, not a
reason to change cell shape.

## Test G2: flood channel at an angle (PASS: alignment matters)

Straight channel, slope 0.01, n 0.035, steady flow, on FloodSim's own CPU solver. Exact answer: Manning normal depth.

![flood angle](gridshape/figures/g2-flood-angle.png)

| width (cells) | walls, 15° / 30° / 45° | sloped banks, 15° / 30° / 45° |
|---|---|---|
| 4 | +62 % / +203 %* / +470 %* | +29 % / +41 % / +31 % |
| 8 | +18 % / +30 % / +39 % | +11 % / +15 % / +10 % |
| 16 | +7 % / +12 % / +11 % | +5 % / +6 % / +3 % |

\* still rising at the end of the run. Aligned (0°) is exact at every width.

- Water flowing along a staircase wall keeps hitting the steps; the model loses momentum it should not, so it runs deeper.
  The compressor names **staircase** (|sin 2θ| / cells across): on the bank runs sd 0.156 to 0.051, null p 0.05; on the wall
  runs (only 10 steady rows) it has inclusion 0.99 but does not pay as a winner.
- What it means for reports: at 1 m, a 10-20 m street between buildings that sits 15-45° off the grid can read
  roughly 7-30 % too deep in this test. In the 2-4 m and subgrid modes the same street is 3-8 cells and the error is far larger.
  This is a sandbox with uniform flow; real storms are not uniform, so the next step is to check whether FloodSim's DEV misses line up with street angle.
- Halving the cells (8 to 16 across) cuts the wall error from ~39 % to ~11 %, not enough alone.
- **Why not hexagons:** hex faces run at 0, 60 and 120°. US street grids meet at 90°, so a hex grid can line up with at
  most one street direction; a square grid turned to the street bearing lines up with both. Triangles (HEC-RAS / Delft3D-FM
  style) can follow any wall, but mean a new solver, a new GPU kernel set and new tests.

## Test G3: HeatSim transport (lead)

A 3-cell warm puff carried 30 steps by HeatSim's scheme keeps 75 % of its peak when the wind runs along the grid and 57 %
at 15° or 45°. Cubic interpolation (`order=3` in the existing call) keeps 98-100 % at every angle. HeatSim's real fields are
smoother than a puff, so this is small in practice; heat is frozen at 0.7.0, so it is logged as a lead only.

## Recommendation

1. **Don't switch any engine to hexagons or triangles.** The cost would be a rewrite of each solver (and FloodSim's GPU
   kernels) and its tests, for no gain in fire, wind, heat or ground.
2. **Flood, fast loop:** two candidate fixes behind off switches. (a) Rotate each project's grid to its dominant street
   bearing (from the OSM roads FloodSim already loads); cost: ingest and output reprojection. (b) Partial-wall faces
   (cut-cell or porosity, as the subgrid mode already does for storage) so a diagonal wall is not a staircase. First, run the
   staircase term on FloodSim's DEV-set misses to see if real errors follow street angle.
3. **Fire:** keep the square level set. The shape error is resolution; finer cells near a fast head (or a higher-order
   scheme) is the fix.
4. **Wind:** keep D3Q19 and the RANS mesh.
5. **H3 hexes:** fine later for summaries (Field Station tiles, neighbourhood stats, the world-model store), never inside a solver.

Confidence: fire verdict 85, flood "alignment matters" 85 (sandbox), flood real-world size 45 (untested on real events),
wind 75 (literature, not tested here), heat lead 70.

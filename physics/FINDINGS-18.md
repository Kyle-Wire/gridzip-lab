# Protocol 18: do FloodSim's wall-check misses follow the river edge? (30 Nov 2026)

Post hoc on spent data (round 1 test towns, Lumber tuning runs, round 2 gauge checks), committed CHI files only, no
model run. A lead for round 4, not a result. Script `physics/flood_edge.py`, numbers `results/physics/flood_edge.json`,
chart `physics/figures/p18-flood-edge.png` (`physics/figures18.py`). Terms: `physlib/terms.py` FLOOD_EDGE.

**A. A held edge reaches the marks almost whole (Lumber, the same box at edge 16.62 m and 16.26 m).** Seven marks wet in
both runs, 2.2-3.5 km above the exit. The median mark took 74 % of the 0.36 m edge change; edge_backwater with
Samuels Lb = 0.7·D/S = 8.9 km predicts 73 %. Spread is wide (shares 0.29 to 0.97, one depth mark 3.9x), and n = 7.
Inside a house-scale box the edge level is close to the town's water level, so the edge must be right to within the
error budget.

**B. Misses are one level per town.** Pooled marks (Little Sioux, Meramec, San Lorenzo round 1; Lumber A19), n = 49.
The per-town offset wins (spread 0.56 to 0.16 m, null p 0.05); edge_reach cannot be told from offsets with four
towns, as expected (each town's marks sit in a narrow x/Lb band). Within a town the 2D model leaves little structure:
what is wrong is each town's level, which is what the edge (or inflow) sets.

**C. Round 2's long reach.** Explaining each gauge miss as a far-end error decaying over the reach would need a far-end
error of −7.7 m (Lumber at Boardman, normal depth there 1.8 m), −12.1 m (Lumber box exit, 1.9 m), −9.1 m (Meramec,
8.9 m) and −1.9 m (Little Sioux, 4.5 m). For Lumber that is impossible: the reach itself runs low along its length.
For Meramec a level a full normal depth higher at the far end is possible (the Mississippi was in flood, as the
round 4 plan says). Little Sioux is ambiguous.

**Lead (not tested here; no network to 3DEP/NLDI from the cloud).** Rule E (FloodSim `src/outlet.js` `cutSections`)
gives every bank cell n = 0.06 and the channel 0.035. Iowa DNR's base level engineering guidance (May 2025, Appendix A,
NLCD 2016, HEC-RAS 2D) uses 0.12 for overbank deciduous, evergreen, mixed forest and woody wetlands (NLCD 41-43, 90),
0.10 for developed land and emergent wetland, 0.04 for pasture and crops. A wide floodplain's depth goes as n^0.6, so
doubling n raises a floodplain-dominated level by about half again. That fits the pattern: Lumber (swamp forest) worst,
Little Sioux (farmland, where 0.06 is already above 0.04) smallest. The round 4 plan keeps "Manning n and sections
exactly as rule E". Suggest: before E4 is computed, fix bank n from NLCD by that table (a rule set in advance, no
tuning), and report rule M with both n rules on the 40 pairs.

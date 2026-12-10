# Protocol 40: heat cycle 2, fix 2: do fixed per-sensor offsets follow the site around each sensor?

Written 10 December 2026 (about 14:45 UTC), before any feature was built or any search run. Spent (DEV) data only, CPU.
HeatSim 0.7.0 frozen. Follows Kyle's order: research, compressor, sandbox, then runs at places picked for the problem.

## Research (opened)
- Protocol 39: most sensor-to-sensor error is a fixed day and night offset per sensor (~25 % of spread), sun only ~6 %.
- Bosch et al. (arXiv 2610.29423, Zurich): station anomalies follow tree canopy within 100 m (cooling), building
  volume within 500 m (warming), elevation and distance to the lake (cooling); low-cost networks need representative
  siting. Gubler & Brönnimann 2021 (Bern LCD network): daytime bias 0.6-0.9 K from sun and weak ventilation, differing
  by site; night bias small.
- HeatSim runs on a 300 m grid: anything inside a cell (a tree over the sensor, the paving under it) is not in the model.

## Rows and target
Networks with sensor coordinates here: Amsterdam, Basel, Bern, Biel, Ghent, Rennes, Zurich (sites CSV) and NYC 2018,
2019 (hyperlocal.csv): 9 networks. Per sensor, on its departure from the network hourly mean (model - obs, as P38/P39),
fit d = a_day + a_night + c . S on all hours; y_day = a_day, y_night = a_night, each centred per network. Two searches.

## New compressor terms (physlib HEAT_SITE, committed with this protocol's code)
From ESA WorldCover 2021 10 m (CC BY 4.0): tree, built, grass/low and water fractions within 50, 100 and 250 m; distance
to the nearest water pixel within 1 km. From Copernicus DEM GLO-30: elevation relative to the network median. From
HeatSim's own 300 m layers (the 7 European cities only, second search): the cell's tree, built and building height, and
the sub-cell contrasts (tree within 100 m minus the cell's tree; built within 100 m minus the cell's built).

## Pass rule (fixed now)
A site term is a lead for a HeatSim fix only if the search names it, it transfers when each network is left out in
turn (at least 7 of 9), clustered chance check p <= 0.05 (null shuffled within networks), and the named set cuts the
left-out networks' offset spread by >= 15 % (median over folds). If no term passes for day or night, the offsets are
treated as calibration/mounting and go to scoring (a per-sensor offset learned on DEV days), not to HeatSim.
If one passes: sandbox (synthetic sensors with a planted site term and planted calibration noise; the term must be
recovered within 25 % and the noise not), then the fast loop on the networks with the widest offsets.

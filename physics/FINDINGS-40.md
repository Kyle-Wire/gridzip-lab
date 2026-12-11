# Findings 40: heat cycle 2, fix 2: per-sensor offsets do not follow the site; treat them as calibration/mounting

Protocol: `physics/PROTOCOL-40.md` (pushed before running). Spent (DEV) data, CPU, HeatSim 0.7.0 unchanged.
New compressor terms: `physlib.terms.HEAT_SITE` (tree/built/open-ground fractions at 50-250 m, water nearness,
elevation) and `HEAT_SITE_CELL` (HeatSim's own 300 m cell values and what lies inside the cell). Features:
`physics/heatc2/p40_features.py` from ESA WorldCover 2021 10 m (CC BY 4.0) and Copernicus DEM GLO-30, read from their
public buckets; `results/physics/p40_site_features.parquet`.

## Result: no site term passes (rule: named, transfers in >= 7 of 9, clustered p <= 0.05, held-out cut >= 15 %)
| Search | Sensors | Offset spread | Named | Transfer | Held-out cut (median) |
|---|---|---|---|---|---|
| Day, 9 networks | 1,220 | 1.05 °F | water nearby (obs warmer) | 7 of 9 | 3 % |
| Night, 9 networks | 1,220 | 1.25 °F | open ground within 100 m (obs cooler), water nearby (obs warmer) | 7 of 9 | 8 % |
| Day, 7 European + HeatSim's cell | 510 | 1.40 °F | built cover of the cell | 4 of 7 | -6 % |
| Night, 7 European + cell | 510 | 1.68 °F | water nearby | 6 of 7 | 3 % |
All clustered p = 0.05 (the floor with 19 shuffles). The named terms make physical sense (water keeps sensors warm,
open ground cools fast at night) but each explains under a tenth of the offsets on a network it never saw. Trees within
50-250 m, paving, elevation and what lies inside the 300 m cell are not named at all.

## Verdict (words fixed beforehand)
The fixed per-sensor offsets are treated as calibration/mounting, not missing HeatSim physics. They are about a quarter
of sensor-to-sensor spread (Protocol 39). Per the protocol they go to scoring: a per-sensor offset learned on DEV days.
Because that would lower every published street-sensor error, it is built only as an off-by-default scoring option and
both numbers are always reported; adopting it is Kyle's call. Zurich stands out (offset spread 1.9-2.1 °F, many sensor
groups) and is the network to ask about sensor types and mounting.

## Leads kept
Open ground at night and water nearness are real but small (under 10 %); keep them as candidate street-layer terms for
when HeatSim's 2 m street layer is scored, not the 300 m grid. Next fast-loop fixes for heat cycle 2 come from the
Protocol 38 compressor: the station node's morning timing, calm hours, and the waste-heat daily shape.

Chart: `physics/figures/p40/08-site-vs-offset.png`. Results: `results/physics/p40_compress.json`.

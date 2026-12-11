# Protocol 44: heat cycle 4 lead, station-height correction of the anchor (fast loop, DEV)

Written 10 Dec 2026, 4:35 PM ET, before scoring. Lead from the compressor thread's afternoon read (gridzip-lab 7352ee8,
PROTOCOL-38C A12): 1.3 K of the 2.2 K Zurich-Basel afternoon gap is the anchor level. Per-station afternoon
increments (ISD - model station, c3f run): Zurich Kloten -0.75, Affoltern -0.85, Dubendorf -1.06, Fluntern (558 m)
-1.70, Laegeren (843 m, ridge) -5.01 K; the model is flat (one ERA5 point), so stations above the city read cold.

Candidate (scoring and anchoring rule only, no physics): before the hourly median, each ISD reading is moved to the
network's height: T + 0.0065 K/m x (z_station - z_ref), z_station from NOAA isd-history ELEV(M), z_ref = median
Copernicus DEM GLO-30 height of the network's sensors (p40_site_features). 0.0065 K/m = ICAO standard atmosphere
lapse rate (ICAO Doc 7488). Applied to the c3f runs (half pair + night exchange 0.4), rescored with p41 scoring.

Pass rule (fixed now): against c3f (raw 1.732 K): pooled raw RMSE >= 0.05 K better, no window worse by > 0.05 K,
>= 5 of 7 cities not worse by > 0.02 K (cities without elevated stations should barely move).

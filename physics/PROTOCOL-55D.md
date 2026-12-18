# Protocol 55D: how much can downscaling recover? (side experiment, all models)

Written 18 Dec 2026 by the thread "Test how much downscaling can recover", **before any field or station record was
read** (one HRRR metadata file and one ERA5 file listing were opened to check the routes). Kyle asked for it on
18 Dec 2026 21:30Z ("This is just more of like a side experiment, so I'm okay with exploring this ... go for it").
Coordinator scope note (21:30Z): CPU only, DEV only, no frozen model code touched, no GPU. Standing approval class
(rule 9: T0-T2, CPU < 1 h per step, DEV, proposal pushed first). No engine is changed, so no engine EXP id; cloud runs
carry no THE-COW run id. Amendments are appended, dated, never edited.

## Question

Kyle: "how much signal can you pull? Can the compressor be used as a downscaler? Should we geographically weight data?"

Downscaling cannot create detail; it borrows it from things known at fine scale (terrain, land/water, roughness).
So the measurable question is: **of the fine-scale detail that a ~27 km field (ERA5 scale) loses, what share does a
fine map plus coarse weather put back, and where is the hard ceiling?** Every SPARC engine is forced by coarse
weather (heat by ERA5/stations, fire and surge by wind, flood by rain), so the answer bounds what any downscaler could
buy any of them before anyone builds one.

## Design (perfect-model test, then real stations)

**Truth field.** HRRR 3 km analysis (f00, `hrrrzarr` on AWS, public domain): 2 m temperature (TMP), 2 m dew point
(DPT), 10 m wind speed (from UGRD, VGRD). Rain: HRRR 1 h precipitation (APCP_1hr) from the 00Z forecast, hours f01-f24
(a forecast, used here only as a physically consistent 3 km rain field).

**Three boxes, picked for contrast** (not one place): `ne` = northeast-1 wind box 38.6-41.6 N, 76.4-72.7 W (coast,
cities, flat); `app` = central Pennsylvania ridge and valley 40.0-42.5 N, 79.5-76.4 W (out of region, terrain);
`co` = Colorado Front Range 38.5-41.0 N, 106.9-103.6 W (out of region, high terrain, the stress case).

**Days.** 2025 only (2024 is spent for wind pin A), day of year divisible by 8 (46 days). Analysis hours 00, 06, 12,
18 UTC. Split by day: **train** = day of year divisible by 16, **test** = the other half (8 mod 16). The day is the
independent unit (residual gate): every score carries a day-block bootstrap 90 % interval.

**Coarsening.** Block mean over 9 x 9 HRRR cells (27 km; ERA5 is ~28 x 21 km here). Coarse-only baseline B0 =
bilinear interpolation of the block means back to 3 km. Sub-grid detail = fine minus B0.

**Fine map (static, from HRRR's own surface fields).** Terrain height HGT, land/water LAND, roughness SFCR and
vegetation VEG (mean of a 15 Jan and a 15 Jul analysis), and derived: height above the coarse-mean height (dz),
terrain position at 6 and 15 km, slope, aspect, distance to water, land fraction difference to the coarse cell.

**Downscalers (cheap to rich):**
- B0 bilinear (no map).
- P1 physics only, no fitting: temperature dz x -6.5 K/km; dew point dz x -2.0 K/km; wind speed by a log-law
  roughness swap at a 60 m blending height (z0 fine vs coarse-mean z0); rain none.
- L1 ridge regression on the map terms, their products with day/night, and the coarse state (fitted on train days).
- G1 learned decoder: gradient-boosted trees (sklearn HistGradientBoosting) on the same inputs plus the 3 x 3 coarse
  neighbourhood. This is "the compressor as a downscaler": a decoder that rebuilds the fine field from a small code
  (the coarse field) and a shared map.
- O1 static oracle (ceiling, not a method): each pixel's mean sub-grid detail per UTC hour, taken from the **test**
  days themselves. It is the best any fixed map pattern could do.

**Scores.** Recovered share = 1 - MSE(method) / MSE(B0) over land and water pixels, test days. Also MAE. Three
holdouts: (a) test days, same pixels; (b) test days on held-out tiles (checkerboard of 3 x 3 coarse-cell tiles, the
learner sees only the other colour); (c) transfer: train on two boxes, score on the third.

**Compressor reading.** Bits per pixel to send the fine field to a stated step (0.1 K, 0.1 K, 0.1 m/s, 0.1 mm) given
the coarse field, under a Gaussian code with the measured error: bits saved by a method = 0.5 log2(MSE(B0)/MSE(m)).
The map is counted (gridzip rule): its own lzma size at the same steps, spread over the hours it serves. Plus a
`codelen.lawsearch` run on the temperature detail to see whether MDL picks a lapse-rate-like law on its own.

**Real stations (DEV).** ASOS/ISD (FM-15) temperature, dew point, wind at every ASOS in the three boxes, **except**
the ten wind pin A TEST stations (spent, left out). Same test days and hours. Compare at each station: B0, P1, G1
(fed by the blurred HRRR), raw HRRR, and the same downscalers fed by **real ERA5** (NSF NCAR copy, 2 m t/d and 10 m
u/v, Copernicus licence) instead of blurred HRRR. Station elevation from ISD. Known weakness, written now: HRRR
assimilates these stations, so raw HRRR is a hard bar near them.

**Geographic weighting (Kyle's question).** In the HRRR world, treat the fine field at the ASOS locations as
stations. Correct G1's field at every other pixel with the stations' G1 errors spread by (W-d) distance only,
Gaussian 40 km, and (W-s) distance x similarity (height difference scale 150 m, land/water match, roughness ratio).
Score at all non-station pixels on test days.

## Forecasts (written before any data)

Recovered share of sub-grid MSE, test days, same pixels (holdout a):

| Variable | Box | P1 physics | G1 learned | O1 static ceiling |
|---|---|---|---|---|
| 2 m temperature | ne | 10 % | 40 % | 40 % |
| | app | 35 % | 60 % | 60 % |
| | co | 50 % | 70 % | 70 % |
| 2 m dew point | ne / app / co | 0-20 % | 25 / 35 / 45 % | similar |
| 10 m wind | ne / app / co | 10 / 10 / 5 % | 35 / 35 / 40 % | similar |
| 1 h rain | all | 0 % | 5 % (0-15) | 10 % |

- Held-out tiles (b) lose 5-10 points against (a); transfer (c) loses 10-25 points, worst into `co`.
- Bits: the map saves 0.3-0.9 bits per pixel for temperature in `app`/`co`, about 0.2-0.4 in `ne`, under 0.1 for
  rain. The map's own cost is under 0.01 bit per pixel per hour once spread over a year of hours.
- lawsearch picks a dz term with slope between -4 and -9 K/km for temperature (lapse rate), with a day/night split.
- Stations (DEV): G1 fed by real ERA5 cuts station temperature MAE against bilinear ERA5 by 20-40 % in `app`/`co`,
  under 15 % in `ne`; it does not beat raw HRRR anywhere (HRRR sees the stations). Wind: under 10 % at stations.
- Geographic weighting: W-s beats W-d by more than 10 % in MSE for temperature in `co`; about the same in `ne`.

**What would change a plan:** if G1 on real ERA5 at stations gets within 10 % of raw HRRR for temperature or wind, a
learned downscaler could stand in for HRRR before Aug 2016 (Sandy, the ERA5-anchored wind file) and outside HRRR's
domain. If rain stays under 15 %, rain detail must come from radar (MRMS), never from downscaling. Both are input
ideas for the 15 Jan review, not changes to any frozen model.

## Not done here

No engine change, no TEST or SEALED data, no GPU, nothing feeds a report. Results go to `physics/downscale55/results/`,
a write-up `physics/FINDINGS-55D.md`, and one CHI `docs/standards/CHANGE-REQUESTS.md` row for the 15 Jan review.

## Amendments

(none yet; deviations found while running are listed in FINDINGS-55D.md "Disclosures and deviations")

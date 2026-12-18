# Findings 55D: how much can downscaling recover? (side experiment, all models)

Protocol: `physics/PROTOCOL-55D.md` (pushed 18 Dec 2026, commit 912120e, before any field or station was read).
Code and tables: `physics/downscale55/` (`fetch.py`, `analyze.py`, `stations.py`, `plot.py`, `results/`).
CPU only, cloud, about 25 minutes of compute in all. DEV only: no TEST or SEALED data; the ten wind pin A TEST
stations were left out. Nothing here changes any engine or report. Everything below is modelled unless it says
"airports" (then it is scored against NOAA ISD/ASOS observations).

## Short answer

1. **The fine map is worth a lot for temperature and wind, almost nothing for rain.** Rebuilding HRRR's 3 km field from
   a 27 km (ERA5-scale) copy plus the terrain, land/water and roughness map puts back, on days the decoder never saw:
   air temperature 56 % (Northeast coast), 46 % (PA ridges), 75 % (Colorado) of the lost detail; wind speed 41 / 34 /
   30 %; dew point only 12 / 12 / 22 %; one-hour rain about 0 % (-5 to +4 %, inside noise).
2. **But ERA5's real problem is not its resolution.** At 84 airports, ERA5's temperature error is 1.27 K (Northeast).
   Only 0.17 K of that is fine detail the map can fix; 0.25 K is ERA5 having the weather itself slightly wrong at
   27 km, which no map can fix; 0.82 K stays even with HRRR 3 km. Feeding real ERA5 through the learned decoder cuts
   airport error by 7 / 7 / 16 % for temperature and 4 / 5 / -3 % for wind (vs plain ERA5), and stays far from HRRR.
   So downscaling ERA5 cannot stand in for HRRR. What closes the red part is assimilation: HRRR/URMA after 2016,
   station anchoring before (wind pin A's anchored ERA5 got +14-24 %).
3. **Yes, the compressor can be the downscaler.** The learned decoder (coarse field + shared map -> fine field) saves
   0.57 / 0.44 / 1.00 bits per pixel per hour for temperature. The map itself costs 0.002-0.003 bits per pixel per hour
   when spread over a year of hourly fields, so it pays for itself hundreds of times over. The MDL law search, given
   only candidate terms, picked the lapse rate on its own: -7.7 K/km by day, -4.9 K/km at night.
4. **Geographic weighting: similarity beats distance, but only matters when the map isn't used.** Spreading station
   errors by distance alone over 40 km made the decoded field worse everywhere (-18 to -41 %); weighting by
   similarity (height, land/water, roughness) cut that harm to -3 to -20 %. In a tuned exploratory check, on the plain
   smoothed field similarity weighting fixed 16 % of temperature detail error in the Northeast and Colorado vs 3-7 % by
   distance; after the learned decoder, stations added only 1-4 %. In this perfect-model test the stations carry no
   weather error, so this says nothing yet about real stations fixing ERA5's red part (that is pin A's anchor).

## Charts (`physics/downscale55/results/figures/`)

- `05-error-budget.png`: where airport error comes from (floor, map-fixable, not fixed, ERA5 weather). **Start here.**
- `01-recovered.png`: share of lost detail put back, every method, variable and box, 90 % day-block ranges.
- `02-bits.png`: the compressor reading (bits per pixel per hour), with the map's own cost.
- `03-map-co-T.png`, `03-map-app-T.png`, `03-map-ne-WS.png`, `03-map-ne-R.png`: one test hour, truth / input /
  rebuilt / still missing.
- `04-stations.png`: airport errors for every source.

## Numbers

Recovered share of sub-grid squared error on test days (1 - MSE / MSE of plain smoothing), `results/recovered.csv`:

| Variable | Method | Northeast | PA ridges | Colorado |
|---|---|---|---|---|
| Temperature | physics only (lapse rate) | 5 % | 25 % | 66 % |
| | learned decoder, new days | **56 %** | **46 %** | **75 %** |
| | learned decoder, unseen places | 51 % | 32 % | 72 % |
| | learned decoder, trained in the other two regions | **-25 %** | 38 % | 51 % |
| | fixed map pattern (oracle, cheats) | 37 % | 44 % | 77 % |
| Dew point | learned decoder | 12 % | 12 % | 22 % |
| Wind speed | physics only (roughness log law) | 18 % | -3 % | 1 % |
| | learned decoder | 41 % | 34 % | 30 % |
| | learned decoder, unseen places | 36 % | 28 % | 25 % |
| | trained elsewhere | 19 % | 28 % | 10 % |
| Rain, 1 h | best (linear) | 4 % | 2 % | 2 % |
| | learned decoder | -5 % | -1 % | -2 % |
| | fixed map pattern | 0 % | 0 % | 0 % |

Notes: in the Northeast the learned decoder beats the fixed-pattern "ceiling" (56 vs 37 % for temperature), because
coastal detail depends on the weather (sea breeze, onshore vs offshore wind, night inversions over water), and the
decoder sees the coarse wind and humidity. The fixed pattern is a ceiling only for maps used without weather. The
coast also does not transfer: a decoder learned on ridges and mountains makes Northeast temperature worse (-25 %).

Airports (mean hourly error, `results/stations_zone.csv`; 36 / 19 / 29 stations with every source):

| | ERA5 raw | ERA5 + learned | blurred HRRR | blurred HRRR + learned | HRRR raw |
|---|---|---|---|---|---|
| Temperature, K (NE / ridges / CO) | 1.27 / 1.28 / 2.70 | 1.17 / 1.19 / 2.27 | 1.02 / 1.04 / 1.90 | 0.85 / 0.92 / 1.32 | 0.82 / 0.84 / 1.07 |
| Dew point, K | 1.34 / 1.23 / 2.24 | 1.27 / 1.18 / 2.32 | 0.96 / 0.95 / 1.77 | 0.93 / 0.93 / 1.64 | 0.90 / 0.95 / 1.51 |
| Wind, m/s | 1.44 / 1.40 / 1.96 | 1.38 / 1.33 / 2.01 | 1.19 / 1.18 / 1.50 | 1.16 / 1.14 / 1.38 | 1.13 / 1.07 / 1.21 |

Station counts improved (ERA5 + learned vs ERA5 blocks): temperature 27 of 36, 11 of 19, 24 of 29; wind 20 of 37,
12 of 19, 10 of 29. The airport is the independent unit here; with 19-37 per box these are rough.

Bits per 3 km pixel per hour to send the detail at 0.1 K / 0.1 m/s (`results/bits.csv`): temperature 4.87 -> 4.31
(NE), 4.84 -> 4.39 (ridges), 6.11 -> 5.11 (CO); wind 5.07 -> 4.69, 5.20 -> 4.90, 5.96 -> 5.71. Rain's Gaussian code
gets slightly worse with the decoder (heavy tails; the Gaussian is the wrong code for rain, read the MSE numbers).

## Forecasts against results

| Forecast (protocol) | Result | |
|---|---|---|
| Temperature learned 40 / 60 / 70 % | 56 / 46 / 75 % | NE better, ridges worse |
| Physics only temperature 10 / 35 / 50 % | 5 / 25 / 66 % | close |
| Dew point learned 25 / 35 / 45 % | 12 / 12 / 22 % | miss: humidity detail is mostly weather |
| Wind learned 35 / 35 / 40 % | 41 / 34 / 30 % | hit |
| Rain about 5 % (0-15) | -5 to +4 % | hit (no recoverable rain detail) |
| Unseen places lose 5-10 points | 3-14 | hit |
| Transfer loses 10-25, worst into CO | worst into NE (-81 points for temperature) | miss: the coast is its own regime |
| Map saves 0.3-0.9 bits (ridges/CO), 0.2-0.4 (NE) for temperature | 0.44 / 1.00, 0.57 | NE and CO higher |
| Map costs < 0.01 bit per pixel per hour | 0.002-0.003 | hit |
| lawsearch picks dz, -4 to -9 K/km, day/night split | dz + dz x night, -7.7 / -4.9 K/km | hit |
| ERA5 + learned cuts airport temperature error 20-40 % (ridges, CO), < 15 % NE | 7 / 16 %, 8 % | miss for ridges/CO |
| Never beats raw HRRR | never does | hit |
| Wind at airports < 10 % | 4 / 5 / -3 % | hit |
| Similarity beats distance by > 10 % (CO), same in NE | CO yes; NE also yes | half |

Plan rules written beforehand: (1) "if ERA5 + learned gets within 10 % of raw HRRR, a learned downscaler could stand
in for HRRR before 2016": **not met** (43 % worse at best). (2) "If rain stays under 15 %, rain detail must come from
radar (MRMS), never from downscaling": **met**, so rain stays on radar.

## What this means for each model (ideas for the 15 Jan review, nothing switched on)

- **Heat:** temperature is the variable with the most map-recoverable detail (half to three quarters at 3 km). A
  map-aware decoder is worth it only where heat starts from ERA5; where it starts from stations or HRRR, the red part
  is already handled. Dew point detail is mostly weather: don't expect a map to fix humidity.
- **Wind (pin A) and fire:** a decoder gets a third of 3 km wind detail but under 5 % at airports from ERA5. This
  agrees with pin A: the airport wind gap is site exposure below 3 km, not 27 km resolution.
- **Flood (rain):** no downscaling of rain. Radar (MRMS) for history, design storms for design.
- **Surge:** bay winds over open water sit in the "coast doesn't transfer" regime; a decoder would need coastal
  training data.
- **Compressor:** the same decoder is a compression scheme whose map pays for itself; a candidate shared "fine-map
  decoder" input layer, scored by bits and by airports, is the natural next step.

## Disclosures and deviations

- 45 days (day of year divisible by 8 in 2025), not the 46 written in the protocol (miscount; no data seen).
- The boxes are the HRRR-grid windows spanning the stated corners, so a little larger than the lat/lon boxes
  (Northeast 37.95-42.05 N, 77.2-71.9 W; Lambert projection). Stations were picked inside the stated lat/lon boxes.
- The first ERA5 read used too small a margin for those windows and failed before scoring; it was re-read with 1.5
  degrees margin. Nothing was scored on the narrow copy.
- Pre-registered geographic weighting left the shrink unstated; 0.2 was used. The tuned sweep
  (`geo_sweep_exploratory.py`, `results/geoweight_sweep_exploratory.csv`) is exploratory: tuned on the first half of
  test hours, scored on the second half.
- Rain truth is HRRR's own 00Z forecast (hours 1-24), not an analysis.
- Coarse block means in the perfect-model part are HRRR's own; the airport part feeds real ERA5, whose terrain differs
  from HRRR's, which is part of why "ERA5 + learned" helps less (the decoder was trained on HRRR-style coarse fields).
- HRRR assimilates these airports, so raw HRRR is an unfair-to-everyone bar near them.
- Licences: HRRR, ISD public domain (NOAA); ERA5 "Contains modified Copernicus Climate Change Service information".

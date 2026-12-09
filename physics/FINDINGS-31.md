# Findings 31: research terms for HeatSim street-air error

9 December 2026. Protocol `PROTOCOL-31.md` (committed before the search). Scripts `physics/heatc2/p31_research_terms.py`
(R1, R3), `p31_budget.py` (error budget), `p31_sensor.py` (R4, added after the budget, post hoc), `figures31.py`.
Terms `physlib.terms.HEAT_C2` (domain `heat_c2`, 12 terms). Numbers `results/physics/p31_heat_*.json`, charts
`physics/figures/p31/`. Spent (DEV) data only: 12 networks with ISD stations (Freiburg has none) + New York 2018 and
2019, 16,531 city-hours, 717 network-days, 1.24 million sensor-hours in R4. HeatSim 0.7.0 unchanged. Temperatures in
deg F with K in parentheses (a difference of 1 K = 1.8 deg F).

## Where the error lives (budget, sensor-hours, station level as shipped)

Total 3.0 deg F RMS (1.67 K). Split into parts that add in the square:

| part | share | RMS on its own |
|---|---|---|
| sensor to sensor at the same hour (siting, shade, sun on the sensor) | 46 % | 2.0 deg F (1.13 K) |
| city-wide, hour to hour (weather) | 20 % | 1.3 deg F (0.74 K) |
| city-wide, time-of-day shape | 18 % | 1.3 deg F (0.71 K) |
| city-wide, whole-season offset | 16 % | 1.2 deg F (0.68 K) |

Protocols 21, 27 and this one's R1 work on the last three. The biggest share had not been searched.

## R1: city-wide hourly miss (protocol 27's reading)

- Search A (protocol 27's 11 terms + 12 new): winner operator, sun_lag, shallow_bl, heatwave_memory, dry_soil;
  sd 1.04 -> 0.935 K; transfers to 9 of 13 left-out networks, so NAMED under the rule. But it only swaps `sun` for
  `dry_soil` (S x soil water, nearly the same column) and adds `heatwave_memory`; the gain over protocol 27's winner is
  0.003 K.
- Search B (new terms only, on protocol 27's residual): heatwave_memory, dry_soil, vpd_day; 0.938 -> 0.935 K;
  transfers 3 of 13: NOT named. Every single new term alone moves the spread by under 0.002 K.
- Verdict: the literature terms add nothing that carries over to the city-wide hourly miss. Nulls: sensor shields
  city-wide (`shield_rad`, `shield_dir`), longwave (`ld_gap`, `ld_gap_night`), `diffuse`, `low_sun`, `after_rain`,
  `vpd_day`, `weekend`, `deep_bl_day`.

## R3: daily peak miss (new reading)

Winner sun + heatwave_memory; sd 0.62 -> 0.55 K (1.12 -> 0.98 deg F); transfers 11 of 13: NAMED. Model daily maxima run
cold on sunny days (-0.0036 K per W/m2 of daily-mean sun) and in heat waves (-0.043 K per K that the 3-day mean sits
above the 30-day mean; a 5 K / 9 deg F heat wave makes peaks about 0.2 K / 0.4 deg F colder than the model's normal).
The city fabric holds more multi-day heat than the slab does.

## R4: sensor-to-sensor spread (post hoc, added after the budget)

Each sensor's departure from its network's hourly mean, with four per-sensor columns learned on odd days and scored on
even days: night offset, day offset, gain on sunlight, gain on sun/wind (passive-shield form).
- Offsets alone explain 14 %; adding the sunlight gain 44 % (sd 1.14 -> 0.86 K, 2.05 -> 1.54 deg F); sun/wind adds
  1.6 % more. The compressor keeps all four and they transfer to 12 of 12 left-out networks (Novi Sad has too few hours).
- 36 % (Birmingham) to 66 % (Zurich) per network.
- So the largest share of HeatSim's street error is how much more (or less) each spot heats in sunshine than the model
  says. Two causes fit and this data cannot separate them: real sunlit vs shaded microsites (the 300 m air grid has no
  2 m shade; HeatSim's street layer does, but only for PET), or sensor radiation error (ZHAW's Bern network: sun
  exposure was the most important factor, a linear correction cut one station's RMSE 1.16 -> 0.39 K).

## Other facts

- ERA5 downward longwave is on average 30 W/m2 BELOW HeatSim's clear-sky formula with the cloud blend (sd 23) at these
  places. It shows no street-error signal once the station level is applied (the level absorbs it); it matters for
  unanchored runs and the open-site node.
- PET (HeatSim's own `heatsim.pet.pet`, W&G 2018): +1 K air alone -> +1.0 K PET (sunny street), +0.9 K (calm night);
  +1 K radiant -> +0.4 to 0.5 K PET; halving the sidewalk wind -> +2.9 K (+5.2 deg F) PET in sun, +1.0 K at night. So air
  error passes into PET about one for one, and the still-air floor (protocol 21) is a larger PET lever than anything here.
  No PET or radiant-temperature measurement has been read; PET error itself is unmeasured.

## Expectations (written in the protocol) vs outcome

- `ld_gap_night` enters R1: NO. `shield_rad` beats plain `sun` by day: NO. `weekend` and `after_rain` null: YES.
  `heatwave_memory` enters R3: YES.

## Leads for heat cycle 2 (each off by default, under rule 10)

1. Sensor sun exposure (largest): compute each sensor's sun/shade share with the street layer's own geometry (Overture
   footprints, canopy height) and test whether the odd-day sun gains follow it. If they do, a 2 m street air read-out
   with local shade is real physics to add (switch off = bit-identical). If not, it is sensor radiation error: correct
   the scoring, not the model.
2. Heat-wave memory: a slower storage term (deeper fabric layer) so stored heat carries across days; score on daily peaks.
3. Longwave from ERA5 (`HEATSIM_LONGWAVE=forcing`) for unanchored runs and the station node, not for anchored streets.

# Protocol 31: research terms for HeatSim street-air error (heat cycle 2 triage)

Written 9 December 2026, before the search below was run. HeatSim is frozen at 0.7.0 for launch; nothing here changes
the shipped model. Data: the same SPENT (DEV) set as protocol 27 (12 FAIRUrbTemp networks with ISD stations, Freiburg
has none so it drops out; New York 2018 and 2019 hyperlocal), HeatSim 0.7.0 `phys_all_passing` runs, ERA5 forcing as
cached on THE-COW, including the `cds_lw_` files (ERA5 downward longwave) made for swing study 5 on 24 Nov. CPU only.

Why: Kyle (9 Dec) asked for research on what could shrink heat error further, turned into compressor terms. Protocol 27
named sun, sun lag, shallow night layer and the waste-heat shape. This protocol adds terms from the published
literature that protocol 27 did not carry, and asks which of them still pay once protocol 27's terms are in.

## Literature behind each new term (sources opened 9 Dec 2026)

- Passive radiation shields on street sensors read warm in strong sun and light wind: about +-1 K for good shields,
  up to 6 K for simple ones (ZHAW METEnvia blog, 30 Mar 2022, on the Bern network that is in this set); a non-ventilated
  sensor read up to 2.8 C high on a bright south facade and its error depended strongly on wind (PubMed 38475098).
  -> `shield_rad` S/U and `shield_dir` S_dir/U (the second for sensors in direct sun).
- ERA5-Land underestimates air temperature more where impervious cover is higher (Yu et al. 2026, Urban Climate 69,
  103088, abstract on PNNL's page). -> `heatwave_memory` (multi-day build-up of stored heat, which a reanalysis with no
  city cannot hold) and `dry_soil`.
- SOLWEIG's wall-temperature scheme changed mean radiant temperature by up to 2.5 C near sunlit walls at 09:00 and
  -0.6 C at 21:00 (Wallenberg et al. 2026, GMD 19, 1321): the timing of wall heat by facade aspect matters. -> `low_sun`
  (sun low in the sky, the hours when sunlit walls rather than roofs and roads take the beam) and `diffuse` (diffuse
  light reaches shaded canyons, beam does not).
- HeatSim 0.7.0 builds downward longwave from a clear-sky formula (Brutsaert 1975, Crawford and Duchon 1999 cloud
  blend, `canopy.py`); swing study 5 found ERA5's own longwave improved every window. -> `ld_gap` and `ld_gap_night`
  (ERA5 Ld minus the formula's Ld).
- Anthropogenic heat follows traffic and buildings; the LUCY-based LQF model cuts road traffic by 20 % on weekends and
  holidays, and London's city-wide mean peaks near 10-12 W/m2 (Theoretical and Applied Climatology,
  doi:10.1007/s00704-018-2367-y, LQF vs GQF for Greater London). -> `weekend`.
- Wet surfaces after rain cool by evaporation; drier soil heats more. -> `after_rain` (e^(-t/12 h)) and `dry_soil` S . sm.
- Evaporative cooling by street trees and lawns grows with vapour pressure deficit. -> `vpd_day`.
- A deep afternoon mixed layer dilutes street heat. -> `deep_bl_day` [sun up] . 1000 / h_BL.

## Readings (as protocol 27)

R1: network-mean street air error (model with station level, minus observed, centred obs; New York at the half hour)
per city-hour, each network's mean removed. Folds: leave one network out.
R3 (new): daily peak error per network-day: mean over sensors of (model daily max minus observed daily max), each
network's mean removed. Context: daily means / maxima of the forcing. Folds: leave one network out.

## Searches

A. Pool = protocol 27's eleven terms + the new terms; up to 5 terms, beam 6, robust, AR(1) residual code. Report the
   winner and whether any new term enters.
B. y minus the protocol 27 R1 winner (operator, sun, sun_lag, shallow_bl, qf_shape) fitted on all rows; pool = new terms
   only. This leaks the global fit into the folds; it is a ranking aid, not a test.

## Rules (fixed now)

- A term is named only if it saves bits on the full set AND transfers (saves bits) on at least 9 of 13 left-out networks.
- Expectations written now: `ld_gap_night` enters R1 (night longwave), `shield_rad` enters by day ahead of plain `sun`,
  `weekend` and `after_rain` do not pay, `heatwave_memory` enters R3.
- Translate every named size to PET with HeatSim's own PET (`heatsim.pet.pet`, the W&G 2018 model) by finite
  differences at a sunny afternoon and a calm night; report in deg F with deg C/K in parentheses.
- Nulls are results. Nothing here is a test of HeatSim; any fix built from it waits for heat cycle 2 under rule 10.

# Protocol 43H: heat cycle 3, cold nights (fast loop on top of the half-strength pair)

_Renumbered 42H/43H at merge (11 Dec 2026): the compound-flood and sea-level threads also took 42 and 43. Script and result file names (p42_*, p43_*) are unchanged._

Written 10 Dec 2026, 1:15 PM ET, after the triage below (spent DEV data only) and BEFORE any candidate is scored.
Kyle (10 Dec, 12:41 PM ET): "Keep going if you think you can find more. Start cycle 3". Pipeline: research ->
compressor -> sandbox -> fast loop (project rule 10). New baseline: HeatSim branch claude/project-thread-wigu4k with
`HEATSIM_STATION_DELTA=1 HEATSIM_STREET_DELTA=1 HEATSIM_PAIR_WEIGHT=0.5` (passed the Sydney exam), 7-city DEV score
3.22 °F (run k050).

## Triage (physics/heatc3/tri*.py; results/physics/p43_triage_*.txt)

1. Night (0-5 h) street error -0.82 K, evening -0.73 K; worst on clear calm nights (-1.23 K) and after sunny days.
2. Split against ERA5 2 m air (night, city-hour means): ISD stations sit +0.37 K above ERA5 whatever the sky; the
   model's station value sits -0.11 K (clear: -0.45 to -0.51 K); model streets +0.57 K; MEASURED streets +1.86 K
   (clear calm +2.46 K). The miss is on the street side: model street air at night stays near the reanalysis 2 m air and
   cools with clear skies as it does, while real street air stays 1.3-2.5 K warmer.
3. The night miss is the same at leafy, open and dense sensors (thirds by built fraction within city: -0.91, -0.80,
   -0.69 K): not a missing dense-urban heat source, but something every street shares.
4. Compressor screen (physlib.scan.screen, groups = city, rotation null): within-city the night/evening miss follows a
   shallow ERA5 boundary layer (rho +0.40), the station level (+0.43), rain (+0.28: after rain less cold), clear x calm
   (-0.22) and the previous day's sun (-0.17); all p 0.004. The model's own street-station contrast does not predict it
   (rho 0.007): the model is not just "too small by a factor".

Reading: the slab (the air above the canopy that street air mixes with) relaxes toward the reanalysis 2 m air
(TAU_BG 3 h). On a stable night that 2 m value is the bottom of the rural surface inversion; the air a city's canopy
mixes with is warmer. Research basis: urban boundary layers stay weakly mixed and warmer than the rural surface
inversion at night (Oke et al. 2017, "Urban Climates", ch. 5 and 7; Barlow 2014, Urban Climate 10, 216-240).

## Candidates (each a switch on top of the half pair; off = bit-identical)

| Label | Switch | What it does |
|---|---|---|
| c3a | `HEATSIM_BG_HEIGHT=blending` | slab background moved from 2 m to slab height by a reference-grass column (study 1) |
| c3b | `HEATSIM_LONGWAVE=forcing` | ERA5 sky longwave instead of the cloud formula (study 4; P41: 7/7 cities, 0.006 K short alone) |
| c3c | `HEATSIM_STATION_NODE=mo` | Monin-Obukhov split of the station node, stable nights tie it to cold grass (study 4) |

All three already pass their sandbox cases (studies 1 and 4; re-run below under each switch with the pair on). A new
knob (e.g. slab relaxation by stability) is built only if one of these points the way.

## Pass rule (one line, fixed now)

Against k050 (3.22 °F): pooled raw RMSE at least 0.05 K better, no window worse by more than 0.05 K, at least 5 of 7
DEV cities better. Internal offset-removed score shown beside it.

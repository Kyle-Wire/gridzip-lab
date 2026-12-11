# Protocol 38: is the per-sensor sun response real shade or sensor error? Then sun and soil switches through BO

Written 10 December 2026 (about 02:45 UTC), before any of the checks below were run. HeatSim 0.7.0 stays frozen;
anything built here is an off-by-default switch on a HeatSim branch. Spent (DEV) data only. CPU only.

## Part A: shade or sensor (data only, same 13 networks as Protocol 31)

Per sensor, its departure d = (model - observed) minus the network's hourly mean, as in Protocol 31 R4. Fitted per
sensor on all hours: d = a_day + a_night + g . S (S in kW/m2). Then three readings that separate a real sunlit spot
(hot ground and walls that store heat) from a passive radiation shield reading warm in sun (no storage):

- A1 carry-over: each sensor's mean d over 1-4 h after sunset, minus its mean d over the 3 h before sunrise. Stored
  heat makes sun-hot spots (g < 0) stay warm into the evening, so corr(g, carry) > 0 means storage.
  Pass rule for "storage present": Spearman r > 0.2 over sensors and the same sign in at least 9 of 13 networks.
- A2 lag: per sensor, d = ... + g0 . S(t) + g1 . S(t-2 h). A radiation error follows the sun at once (g1 ~ 0); a heated
  surface lags (g1 the same sign as g0). Pass rule for "lagged": median g1/g0 > 0.25 with sensors pooled, and > 0 in at
  least 9 of 13 networks.
- A3 mounts (New York only): sensors on street trees vs light poles (NYC metadata `Install.Type`). Shade makes
  tree-mounted sensors less sun-hot. Pass rule: median g differs by more than 0.3 K per kW/m2, Mann-Whitney p < 0.01.
- A4 wind: passive shield error falls with wind; if g's share carried by S/U over S (Protocol 31 R4: +1.6 %) is small,
  that leans to real microclimate. Reported, no rule.
Verdict words fixed now: A1 and A2 both pass = "mostly real sunlit microsites"; neither = "mostly sensor radiation
error"; one = "mixed".

## Part B: Protocol 31 re-checked with the clustered chance check (Protocol 37, U1c `null_clusters`)

R1 and R3 searches re-run with null_N = 19 and null_clusters = network (R1, R3) or sensor (R4 sample). A term stays
named only if its clustered p <= 0.05 as well as transferring.

## Part C: sun and soil switches, tuned by BO, read by the compressor (physics/BO-LOOP.md)

Knobs (HeatSim branch, env, off = 0.7.0 bit-identical):
- `HEATSIM_SOIL_FC` field capacity in fW = clip((sm - wilt) / (fc - wilt)), 0.7.0 = 0.30; BO range 0.22-0.45.
- `HEATSIM_SOIL_WILT` wilting point, 0.7.0 = 0.12; BO range 0.05-0.18.
- (sun) `HEATSIM_GRASS_SKIN` already exists (0 = off); BO range 0-6 K, the station node's daytime skin term that
  Protocol 27 and the sweep both point at.
DEV set (fast loop, rule 10): Bern 2019, Biel 2023, Amsterdam 2018, Ghent 2019, Rennes 2018, Zurich 2020, Basel 2022
(1 Jul-15 Aug). Score: pooled hourly RMSE of street air with station level (as p27/p31 build it), centred obs.
One-line pass rule: keep a setting only if pooled RMSE falls by >= 0.05 K AND no window (night, morning, afternoon,
evening) gets worse by > 0.05 K AND it helps at least 5 of 7 cities. Budget 8 BO runs per knob set. Then the
compressor (HEAT_C1 + HEAT_C2, clustered null) on BO's best residual: a named, transferring term = next switch.

## Amendment A1 (10 December 2026, about 05:05 UTC, after the soil BO finished, before any grass-skin run was read)

`HEATSIM_GRASS_SKIN` turned out to be a conductance (W m-2 K-1, 0 = off, which falls back to bare soil at about 34),
not a temperature in K as written above. The BO range is therefore 3-34 W m-2 K-1 on a log scale (low = a hotter
daytime skin on the station node), soil knobs at 0.7.0 defaults, budget 6 (not 8) to finish by morning. The off
reference is soil BO run 00 (0.7.0 settings, same DEV set). Pass rule unchanged.

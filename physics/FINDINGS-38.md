# Findings 38: per-sensor sun response is mostly sensor error; soil and sun switches through BO

Protocol: `physics/PROTOCOL-38.md` (written and pushed before any run; amendment A1 dated). Spent (DEV) data only,
CPU only, HeatSim 0.7.0 frozen. Temperatures in °F, with K where the protocol fixed a rule in K. Scripts:
`physics/heatc2/p38_shade.py`, `p38_recheck.py`, `p38_bo.py`, `p38_compress.py`, `figures38.py`.
Results: `results/physics/p38_*.json`. Charts: `physics/figures/p38/`.

## Part A: shade or sensor? Verdict: mostly sensor radiation error

1,347 sensors in 13 networks. Each sensor's departure from its network's hourly mean was fitted against sun.

| Check | Rule (fixed beforehand) | Result | Pass? |
|---|---|---|---|
| A1 evening carry-over (stored heat) | Spearman r > 0.2 and same sign in 9 of 13 | r 0.18, positive in 8 of 13 | no |
| A2 lag (does the sun response lag 2 h?) | median g1/g0 > 0.25 and > 0 in 9 of 13 | median -0.53, positive in 1 of 13 (Birmingham) | no |
| A3 NYC tree vs pole mounts | gap > 0.3 K per kW/m², p < 0.01 | sensors on poles read 3.6 °F hotter per 1,000 W/m² of sun than the model; sensors in street trees 1.6 °F cooler; gap 5.2 °F (2.89 K), p 3e-83 | yes |
| A4 wind share | reported only | S/U term carries about 9 % of the size of the sun term | - |

Neither storage check passes, so by the words fixed beforehand the per-sensor sun gain is **mostly sensor radiation
error**: the sensors react to the sun at once and keep nothing after sunset. A3 says the shade that matters is shade
on the instrument itself. A pole-mounted sensor in full sun reads several °F warm; the same box under a tree canopy does
not. Consequence: the 44 % of sensor-to-sensor spread that Protocol 31 explained by a per-sensor sun gain is mostly a
measurement property, not street air the model is missing. It should be removed from the scoring (or each network
given a sun correction learned on DEV days) rather than built into HeatSim.

## Part B: Protocol 31 re-checked with the clustered chance check

| Search | Named terms | Transfer | Old p | Clustered p |
|---|---|---|---|---|
| R1 city-wide hourly (operator set) | operator, sun lag, shallow mixing layer, heat-wave memory, dry soil | 9 of 13 | 0.05 | 0.05 |
| R3 daily peaks | sun, heat-wave memory | 11 of 13 | 0.05 | 0.05 |

Both survive the stricter check (0.05 is the floor with 19 shuffles).

## Part C: switches tuned by BO, then read by the compressor

DEV set: Bern 2019, Biel 2023, Amsterdam 2018, Ghent 2019, Rennes 2018, Zurich 2020, Basel 2022 (1 Jul to 15 Aug),
563,040 sensor-hours. HeatSim 0.7.0 as shipped: 3.53 °F RMS (1.96 K); night 2.95, morning 3.85, afternoon 4.21,
evening 2.94 °F. The cloud reruns reproduce THE-COW's runs (Bern bit-identical with the switches off).

Pass rule: pooled RMSE down by at least 0.05 K (0.09 °F), no window worse by more than 0.05 K, at least 5 of 7 cities
better.

**Soil water (field capacity, wilting point), 8 tries.** Best: try 5 (0.22, 0.05), 3.51 °F, 0.02 °F better. Every
window and all 7 cities improve slightly (Ghent most, 0.35 °F), but it is a quarter of the pass line, and field
capacity sits on its lower bound, so the knob is soaking up something else (wetter-acting soil cools days a touch).
Drier-acting soil hurts a lot (try 6: 3.75 °F, afternoon 0.4 °F worse). **Fails; stays off.**

**Compressor on the residuals (HEAT_C1 + HEAT_C2, clustered null, 7 folds).** On 0.7.0 and on the best soil try it
names the same set: operator (station level), sensor radiation, calm hours, clear nights, heat-release shape. City-hour
spread 1.73 -> 1.35 °F (0.96 -> 0.75 K), transfers in 5 of 7, clustered p 0.05. The soil try changes nothing it can see.

**Sun on the station node (grass skin), 6 tries** (amendment A1: a conductance, 3-34 W/m²K, lower = hotter daytime
skin). Best: 16 W/m²K, 3.51 °F, 0.016 °F better. Nights 0.09 °F and evenings 0.10 °F better, mornings 0.08 °F worse,
6 of 7 cities better (Zurich 0.05 °F worse). A hotter skin (5 W/m²K) hurts badly (3.72 °F, nights 0.36 °F worse); 34
reproduces 0.7.0. **Fails; stays off.** It trades nights against mornings, which says the station node's timing, not
its daytime level, is what is off (Protocol 27's slab lag).

Compressor on that run: the clear-night term drops out (the switch took it) and a shallow-mixing-layer term comes in;
transfer falls to 4 of 7, clustered p 0.05. So the grass-skin knob and the clear-night term are the same thing seen
twice; a separate clear-night switch would only be worth trying with the morning cost fixed.

## What this means for heat cycle 2

1. Score street sensors with a per-network sun correction for the radiation shield (learned on DEV days), or score at
   night and in shade only, before reading any per-sensor gain as model skill.
2. Soil water is not where the error is. Drop it as a candidate.
3. The compressor's next switches are a calm-hour term on the city-wide miss and the heat-release (QF) daily shape,
   plus the station node's morning timing (the clear-night gain from grass skin costs mornings). These are the cycle 2
   fast-loop candidates.

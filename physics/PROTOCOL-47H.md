# Protocol 47H: model-referee anchor QC for cities with fewer than 3 stations (HeatSim/EXP-2026-005)

Written 12 Dec 2026, before any scoring. DEV only (the c3f runs, 7 DEV cities), Melbourne night04 (spent) reported only.
Owner: HeatSim thread "Improve the heat model under the new standard". T2 scoring, CPU, minutes.

**Why.** A14 (Protocol 46) needs 3+ stations and so cannot act in 2-station cities. Basel's two anchors disagree
strongly: in Protocol 45's station table, Mulhouse airport alone gives afternoons +1.25 K and nights -1.45 K, while
Binningen alone gives +0.29 K and -0.12 K. **This was seen before the rule was written**, so Basel is not a test of
the rule. Only the other cities, and whether the rule leaves them alone, carry evidence.

**Rule (fixed now).** In a city with 1 or 2 ISD stations, the model is the referee. For each station, D = ISD minus
the model's own unanchored station value (the same D as A14). Average D over the run in each window (night, morning,
afternoon, evening). Drop the station if any window mean has |D| > 1.5 K **and** another station in the city has every
window mean within 1.5 K. Never drop the last station. Cities with 3+ stations keep A14 unchanged. Anchor = hourly
median of the kept stations.

**Prediction (fixed now).** (1) In every 1- to 2-station DEV city other than Basel, nothing is dropped, or the RMSE
change is within ±0.02 K. (2) DEV pooled raw RMSE does not get worse than A14 (1.700 K). (3) Basel drops Mulhouse and
improves by at least 0.10 K (stated for the record, not evidence). **Fail** if any non-Basel DEV city gets worse by
more than 0.02 K, or the rule drops a station in a city where both stations look alike (|ΔD| < 0.5 K in every window).

**If it passes:** a candidate switch in HeatSim's anchoring, extending `HEATSIM_ANCHOR_QC`, off by default, which
rides to the next held-out exam. That exam needs fresh 2-station cities, because the 1.5 K line was set on these.

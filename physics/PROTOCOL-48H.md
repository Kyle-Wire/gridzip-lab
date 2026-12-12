# Protocol 48H: night anchors and station siting (HeatSim/EXP-2026-007)

Written 12 Dec 2026, before any run of the cities below and before any temperature is read for them. Engine: HeatSim
candidate c3f (branch claude/project-thread-wigu4k 7313c7d; STATION_DELTA=1, STREET_DELTA=1, PAIR_WEIGHT=0.5,
GTOP_SCALE_NIGHT=0.4). Baseline anchoring: A14 (Protocol 46 QC). Approval: coordinator, pre-approved 12 Dec 14:44Z.

## Why
After EXP-006 the c3f nights are city-level offsets (Basel -0.79, Biel -0.80, Amsterdam -0.55 K cold). Two competing
explanations:
- **H-N1 (siting)**: some anchor stations sit in hollows / cold pools and read colder at night than the model's open-site
  node, so streets anchored on them come out cold. Remedy: drop hollow anchors at night.
- **H-N2 (model)**: the model's night street-minus-open-site contrast is too weak in general, whatever the anchor's
  siting. Amsterdam (all anchors flat polder) being cold, and EXP-005 (dropping hillside Binningen made Basel worse),
  both lean this way. **Our lean before the test: H-N2.**

## Data
- Siting index from outside data only (no temperatures): `physics/heatc3/exp007_tpi.py` -> 
  `results/physics/heatc3/exp007_station_tpi.csv`. TPI = ISD reported elevation - mean Copernicus GLO-30 surface height
  within 2 km of the ISD listed position. ISD positions are rounded (Semmerzake's two ids differ by 8 m), so 20 m is the
  threshold. Copernicus GLO-30 is a surface model (buildings, trees), which biases urban TPI slightly negative.
- New cities (FAIRUrbTemp, **spent DEV, not held-out**: all 12 networks were read in Protocols 27/31/38): Berlin 2020,
  Birmingham 2020, Turku 2020, Novi Sad 2015. Freiburg 2023 has no ISD station in its domain and cannot be scored.
  Novi Sad may fall below the 20-day filter; then it is reported skipped. TPIs listed for these cities are all within
  +-15 m for stations near the networks (far-off North Denes -96 m and Sremska Mitrovica -80 m only if inside a domain).
- Also scored: the 7 fast-loop DEV cities from the c3f runs on THE-COW (Basel reported, but it shaped the hypotheses).

## Rule N1 (H-N1's remedy)
Night window only (local 0-5 h, as Protocols 46/47H): drop A14-kept anchors with TPI < -20 m; keep at least one (the
highest TPI). Other windows unchanged. Script `physics/heatc3/exp007_score.py`.

## Predictions and pass lines (fixed now)
- **P1 (tests H-N2)**: among the new cities that score and whose A14 anchors are all flat (|TPI| <= 20 m), c3f night bias
  (model minus observed, mean over sensor-hours) is <= -0.30 K (streets too cold) in at least 3. If at least half of them are
  > -0.30 K instead, H-N2 is falsified as a general cause. Fewer than 3 such cities: undecided.
- **P2 (tests rule N1)**: N1 passes if it changes the anchors in >= 2 cities (all 11), mean night RMSE change over those
  cities <= -0.05 K, and no city worse by > 0.05 K. **Forecast: N1 fails** (bites in few cities; little gain).
- Reported only: observed and modelled night street-minus-anchor contrast per city.

## Limits
CPU only, about 1 h, hard stop 2 h. Not a held-out test; nothing here can be quoted as skill. No model change follows
from P1 alone: a pass sends H-N2 to Stage 3 research (night canyon/advection terms), with its own proposal.

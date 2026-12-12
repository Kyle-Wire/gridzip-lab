# Findings 47H: model-referee anchor QC for 1-2 station cities: FAIL (HeatSim/EXP-2026-005)

Scored 12 Dec 2026 on THE-COW. c3f runs regenerated at HeatSim 7313c7d (switches STATION_DELTA=1, STREET_DELTA=1,
PAIR_WEIGHT=0.5, GTOP_SCALE_NIGHT=0.4); the A14 column reproduces `results/physics/p46_qc.json` for every city to 2e-16.
Raw RMSE in K, all hours, A14 vs 47H:

| City | Stations | A14 | 47H | Dropped by 47H |
|---|---|---|---|---|
| Bern | 3 | 1.2073 | 1.2073 | (A14 applies) |
| Biel | 2 | 1.3808 | 1.3808 | none (stations alike) |
| Amsterdam | 1 | 1.3050 | 1.3050 | none |
| Ghent | 3 | 1.0032 | 1.0032 | (A14) |
| Rennes | 1 | 0.9564 | 0.9564 | none |
| Zurich | 5 | 1.9570 | 1.9570 | (A14 drops Laegeren) |
| **Basel** | 2 | **1.6621** | **2.0787** | **Binningen** |
| DEV pooled | | 1.700 | **1.825** | |

Predictions: (1) the other cities are unchanged, **held**; (2) pooled not worse, **failed**; (3) Basel drops Mulhouse,
**failed: it dropped Binningen instead**. Verdict: **FAIL**, and the rule is not adopted.

Why: Binningen's mean night D (ISD minus the model's own station) is +1.61 K, while Mulhouse stays inside 1.5 K in
every window. Yet Binningen alone is the better anchor (Protocol 45: Basel night bias -0.12 vs -1.45 K). Binningen is a
slope site above the Rhine plain with warm nights, and the model's open-site node does not represent that (no terrain
in the node). **Lesson: the model cannot referee its own anchors at night**, because its station node has its own
night bias. Any 2-station rule needs an outside referee (a third network, or a terrain/siting class), not the model.

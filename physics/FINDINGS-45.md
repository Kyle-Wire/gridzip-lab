# Findings 45: distance-weighted anchor (A13): FAIL (Ghent)

physics/heatc3/p45_anchor.py, results/physics/p45_anchor.json. Raw RMSE all hours, plain median -> weighted (K):
Melbourne 1.296 -> 1.238 (-0.058, meets 0.05); DEV pooled 1.732 -> 1.687 (-0.046); Basel -0.164 (Binningen weight
0.52 vs Mulhouse airport 0.16), Zurich -0.007, Bern -0.001, Biel/Amsterdam/Rennes 0 (one station), **Ghent +0.175**
(Melle gets 0.24 vs Semmerzake 0.07). Rule: no DEV city worse by > 0.02 K -> FAIL.
Reading: which station anchors a city moves its score by up to ~0.17 K either way (Basel, Ghent), more than any
physics switch this cycle. Distance alone picks the wrong station in Ghent. Next lead: anchor representativeness by
the station's own setting (land cover around it vs the model's station node), scored on DEV first; any rule must be
fixed before it sees Melbourne again (spent, and the length here was fitted on it).

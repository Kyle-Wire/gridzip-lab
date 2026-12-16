# Findings 52H: network metadata vs the night network offsets (HeatSim/EXP-2026-011)

Run 16 Dec 2026 in the cloud (CPU, seconds). Protocol 52H (83f5466, with A1) fixed the rule first. Spent DEV data only.
Script physics/heatc3/exp011_metadata.py; table results/physics/heatc3/exp011_cities.csv; chart
10-exp011-height-vs-night-miss.png in project files heat-model-cycle3/.

- **FAIL as registered.** rho(sensor height, night residual) = **+0.65** (needed <= -0.6; one-sided p for the predicted
  sign 0.98). Berlin and Birmingham are among the LOWEST mounts (2-3 m), not the highest. The sign is the opposite of the
  prediction: higher-mounted networks read warmer against the anchor than the model, not cooler.
- Height cannot be separated from instrument grade here: the research-grade networks (Berlin, Birmingham, Ghent, Rennes,
  Amsterdam) mean residual -0.29 K; the low-cost 3 m networks (Basel, Bern, Biel, Zurich, Turku, Novi Sad) +0.37 K
  (post hoc, named in the protocol). Amsterdam (4 m, research-grade, +0.57 K) breaks both patterns. With n = 11 and
  four distinct heights this is a lead for a fresh network at most, not a result.
- Within-city part not run: Table 1 gives one height per network, and EXP-001 already found the Final_Metadata zip has
  no per-sensor height, shield or mount field for Zurich (every site 3 m). The deferred check may not be possible from
  FAIRUrbTemp at all.
- Physical cap check: a 1-2 m height difference near the ground at night is worth a few tenths of a K at most, smaller
  than the 1.9 K city spread, so height alone could not have explained it even with the right sign.

**Reading.** Network metadata does not explain the night spread. Together with 49H-51H, the line parks until a fresh
network adds rows. If one is picked, choose one that mixes research-grade and low-cost sensors in the same city
(Freiburg-like), so grade can be tested within a city where the city is held fixed.

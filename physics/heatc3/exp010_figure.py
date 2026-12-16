import pandas as pd, matplotlib, sys; matplotlib.use("Agg"); import matplotlib.pyplot as plt
R = sys.argv[1] if len(sys.argv) > 1 else "results/physics/heatc3/"; D = pd.read_csv(R + "exp010_cities.csv"); F = 1.8
fig, ax = plt.subplots(1, 2, figsize=(12.5, 5.4), dpi=150)
for a, col, lab, t in ((ax[0], "anchor_b3k", "Built cover within 3 km of the airport anchors (%)", "H-A, urban-warmed anchors: not found\nrho -0.08 (needed <= -0.6)"),
                       (ax[1], "net_b3k", "Built cover within 3 km of the sensor network's centre (%)", "H-C, city-scale heat: not found\nrho -0.02 (needed >= 0.6)")):
    a.scatter(D[col] * 100, D.resid * F, s=60, color="#222")
    for r in D.itertuples(): a.annotate(r.city, (getattr(r, col) * 100, r.resid * F), xytext=(5, 4), textcoords="offset points", fontsize=9)
    a.axhline(0, color="#999", lw=.8); a.grid(alpha=.25); a.set_xlabel(lab); a.set_title(t, fontsize=11)
ax[0].set_ylabel("Night contrast miss, observed minus model (°F)")
fig.text(0.01, 0.005, "HeatSim/EXP-2026-010, gridzip-lab Protocol 51H. 11 FAIRUrbTemp networks (spent DEV data), nights 0-5 h local, candidate c3f. ESA WorldCover 2021 10 m.", fontsize=8, color="#555")
fig.tight_layout(rect=(0, 0.03, 1, 1)); fig.savefig("/mnt/project-files/heat-model-cycle2/09-exp010-anchor-or-city.png")

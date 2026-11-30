"""Protocol 18W figure: the contrast error by distance from the nearest wall, in grid cells. python physics/figures18.py"""
import json
from pathlib import Path
import numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
j = json.loads((ROOT / "results/physics/contrast_fields.json").read_text())
lp, r, w, site = (np.array(j["ctx"]["lp"]), np.array(j["r"]), np.array(j["ctx"]["wall_cells"]), np.array(j["site"]))
names = {"C": "AIJ Case C", "T": "Tominaga 2021", "E": "AIJ Case E (blind)"}; cols = {"C": "#3b6ea8", "T": "#d9822b", "E": "#4a9a5b"}
fig, ax = plt.subplots(1, 2, figsize=(12, 4.8))
for near, a, title in ((True, ax[0], "Within 4 grid cells of a wall"), (False, ax[1], "4 or more grid cells from a wall")):
    m = (w < 4) == near
    for s in "CTE":
        k = m & (site == s)
        if k.sum(): a.scatter(np.exp(lp[k]), np.exp(r[k]), s=14, c=cols[s], alpha=.75, label=f"{names[s]} ({k.sum()})")
    b, c = np.polyfit(lp[m], r[m], 1); x = np.linspace(lp[m].min(), lp[m].max(), 50)
    a.plot(np.exp(x), np.exp(c + b * x), c="k", lw=1.5, label=f"trend: error grows as speed^{b:.2f}")
    a.axhline(1, c="0.5", lw=.8, ls=":"); a.set_xscale("log"); a.set_yscale("log")
    a.set_xlabel("Model speed relative to its site's median"); a.set_ylabel("Model / measured"); a.set_ylim(0.1, 4.0)
    a.set_title(f"{title}: {m.sum()} points", fontsize=10); a.legend(fontsize=8, loc="upper left")
fig.suptitle("The fast-too-fast, slow-too-slow error is strongest next to walls (compressor names: distance to the wall in grid cells)",
             fontsize=10.5)
fig.tight_layout(); fig.savefig(ROOT / "physics/figures/contrast/contrast_by_wall.png", dpi=150)

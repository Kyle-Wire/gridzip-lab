"""Protocol 41 chart. python physics/heatc2/figures41.py <dir with p41_score_*.json> <out png>"""
import json, sys
from pathlib import Path
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
D = Path(sys.argv[1]); F = 1.8
S = {k: json.load(open(D / f"p41_score_{k}.json")) for k in ("off", "f3b", "f3a", "f3c")}
lab = {"f3b": "ERA5 sky longwave", "f3a": "slab-lag pair", "f3c": "both together"}
col = {"f3b": "#00b894", "f3a": "#257de0", "f3c": "#f47230"}
W = ["night", "morning", "afternoon", "evening"]
plt.rcParams.update({"font.size": 9.5, "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#666666"})
fig, (a1, a2) = plt.subplots(1, 2, figsize=(9.6, 5.3), gridspec_kw=dict(width_ratios=[1.5, 1]))
x = np.arange(len(W) + 1)
for i, k in enumerate(("f3b", "f3a", "f3c")):
    v = [(S[k]["raw"]["windows"][w] - S["off"]["raw"]["windows"][w]) * F for w in W] + [(S[k]["raw"]["rmse"] - S["off"]["raw"]["rmse"]) * F]
    a1.bar(x + (i - 1) * 0.26, v, width=0.24, color=col[k], label=lab[k])
a1.axhline(0, color="#666666", lw=0.8); a1.axhline(-0.09, color="#f47230", lw=1, ls="--", label="pass line, all hours (0.09 °F better)")
a1.axhline(0.09, color="#888888", lw=1, ls=":", label="a time of day worse than this fails")
a1.set_xticks(x, [w.capitalize() for w in W] + ["All hours"]); a1.set_ylabel("change in street-air error (°F RMS)\nbelow 0 = better")
a1.legend(frameon=False, fontsize=8, loc="upper left", bbox_to_anchor=(0, -0.12), ncol=2); a1.set_title("By time of day", loc="left", fontsize=10)
cities = list(S["off"]["raw"]["cities"]); y = np.arange(len(cities))
for i, k in enumerate(("f3b", "f3a")):
    v = [(S[k]["raw"]["cities"][c] - S["off"]["raw"]["cities"][c]) * F for c in cities]
    a2.barh(y + (i - 0.5) * 0.36, v, height=0.34, color=col[k], label=lab[k])
a2.axvline(0, color="#666666", lw=0.8);  a2.set_yticks(y, cities); a2.invert_yaxis()
a2.set_xlabel("change (°F RMS), below 0 = better"); a2.set_title("By city (pair: 4 of 7 better; rule needs 5)", loc="left", fontsize=10)
fig.suptitle("Heat fix 3 on 7 spent cities: 0.7.0 scores 3.53 °F; slab-lag pair 3.16, longwave 3.45, both 3.26", x=0.01, ha="left", fontsize=10.5)
fig.tight_layout(); fig.savefig(sys.argv[2], dpi=200)

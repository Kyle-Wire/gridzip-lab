"""Protocol 40 chart. python physics/heatc2/figures40.py <p40_compress.json> <out png>"""
import json, sys
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
R = json.load(open(sys.argv[1]))
C = dict(blue="#257de0", orange="#f47230", grey="#b0b0b0", ink2="#666666")
plt.rcParams.update({"font.size": 9.5, "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": C["ink2"]})
rows = [("all9_a_day", "Day offsets, 9 networks"), ("all9_a_night", "Night offsets, 9 networks"),
        ("eu7_a_day", "Day offsets, 7 European (+ HeatSim's cell)"), ("eu7_a_night", "Night offsets, 7 European (+ cell)")]
fig, ax = plt.subplots(figsize=(8.2, 4.4)); rng = np.random.default_rng(0)
for i, (k, lab) in enumerate(rows):
    r = R[k]; cuts = 100 * np.array(list(r["heldout_cut"].values()))
    ax.barh(i, 100 * r["median_cut"], color=C["blue"], height=0.5)
    lo = cuts < -30
    ax.scatter(np.maximum(cuts, -30), i + rng.uniform(-0.15, 0.15, len(cuts)), s=14, color=C["ink2"], zorder=3, marker="o")
    if lo.any(): ax.text(-29, i + 0.33, f"{lo.sum()} networks made worse (to {cuts.min():.0f} %)", fontsize=7, color=C["ink2"])
ax.axvline(15, color=C["orange"], ls="--", lw=1); ax.text(15.5, -0.42, "pass line (15 %)", color=C["orange"], fontsize=8)
ax.axvline(0, color=C["ink2"], lw=0.8)
ax.set_yticks(range(len(rows)), [f"{l}\nnamed: {', '.join(R[k]['winner']) or 'none'}" for k, l in rows], fontsize=8.5); ax.invert_yaxis()
ax.set_xlabel("share of a left-out network's sensor offsets explained by site (%)\nbar = median over networks, dots = each network")
ax.set_title("The site around each sensor explains little of its fixed offset\nTrees, paving, open ground, water, elevation; each network left out in turn", loc="left", fontsize=10.5)
ax.set_xlim(-31, 45); fig.tight_layout(); fig.savefig(sys.argv[2], dpi=200)

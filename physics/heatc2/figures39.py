"""Protocol 39 chart. python physics/heatc2/figures39.py <p39_split.json> <out png>"""
import json, sys
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
R = json.load(open(sys.argv[1]))
C = dict(blue="#257de0", orange="#f47230", grey="#b0b0b0", ink2="#666666")
plt.rcParams.update({"font.size": 9.5, "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": C["ink2"]})
nets = sorted(R, key=lambda c: -R[c]["offsets+S"])
y = np.arange(len(nets)); fig, ax = plt.subplots(figsize=(7.4, 6.0))
for k, col, lab, dy in (("X_only", C["orange"], "sun error, shield formula (the fix tried)", -0.27),
                        ("offsets_only", C["grey"], "each sensor's fixed day/night offset", 0.0),
                        ("offsets+S", C["blue"], "offset + sun together (the kind of fit Protocol 31 used)", 0.27)):
    ax.barh(y + dy, [100 * R[c][k] for c in nets], height=0.25, color=col, label=lab)
ax.axvline(20, color=C["orange"], ls="--", lw=1); ax.text(20.5, -0.75, "pass line for the fix (20 %)", color=C["orange"], fontsize=8)
ax.set_yticks(y, nets); ax.invert_yaxis(); ax.set_xlabel("share of sensor-to-sensor spread removed on held-back days (%)")
ax.set_title("Most sensor-to-sensor error is a fixed offset per sensor, not sun\n13 spent street networks, fit on odd days, scored on even days",
             loc="left", fontsize=10.5)
ax.legend(loc="upper left", bbox_to_anchor=(0, -0.13), frameon=False, fontsize=8.5, ncol=1)
fig.tight_layout(); fig.savefig(sys.argv[2], dpi=200)

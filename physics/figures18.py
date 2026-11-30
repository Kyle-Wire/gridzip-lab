import json, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
r = json.load(open("results/physics/flood_edge.json"))
INK, MUTED, GRID = "#1f2328", "#5b636b", "#e3e6e9"; BLUE, ORANGE, GREEN, RED, GREY = "#2f6db5", "#d9822b", "#3f8f5a", "#c4453c", "#9aa1a8"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10.5, "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": GRID})
fig, ax = plt.subplots(1, 3, figsize=(16, 5.6)); fig.subplots_adjust(top=0.76, bottom=0.17, left=0.05, right=0.97, wspace=0.45)
# A
A = r["A_lumber_edge_pair"]; x = np.array([q["x_m"] for q in A["rows"]]) / 1e3; d = np.array([q["d_err_m"] for q in A["rows"]])
xx = np.linspace(0, 4, 50); a = ax[0]
a.plot(xx, 0.36 * np.exp(-xx / (A["Lb_m"] / 1e3)), color=BLUE, lw=2, label="predicted: 0.36 m × exp(−x / Lb)")
a.axhline(0.36, color=GREY, ls="--", lw=1); a.text(0.05, 0.38, "the edge change itself (0.36 m)", color=MUTED, fontsize=9)
a.scatter(x[d < 1], d[d < 1], color=ORANGE, s=45, zorder=3, label="each mark's change")
a.annotate(f"one depth mark +{d.max():.2f} m (off scale)", xy=(x[d.argmax()], 0.78), ha="center", color=MUTED, fontsize=9)
a.set_ylim(0, 0.85); a.set_xlim(0, 4); a.set_xlabel("distance from the box's river exit (km)"); a.set_ylabel("rise in model water at the mark (m)")
a.set_title("A  Lumber: raise the edge 0.36 m", loc="left", weight="bold"); a.legend(frameon=False, fontsize=9, loc="lower left")
a.text(0, -0.2, f"median mark took {np.median(d/0.36):.0%} of the change; the physics says {A['pred_mean_share']:.0%}", transform=a.transAxes, color=INK, fontsize=9.5)
# B
B = r["B_pooled"]; a = ax[1]; names = {"little-sioux-ia-2019": "Little Sioux", "lumber-sc-2016": "Lumber (edge at gauge)", "meramec-mo-2015": "Meramec", "san-lorenzo-ca-2023": "San Lorenzo"}
for i, (k, lab) in enumerate(names.items()):
    ys = [q["err"] for q in B["rows"] if q["site"] == k]
    a.scatter(np.full(len(ys), i) + np.random.default_rng(i).uniform(-0.15, 0.15, len(ys)), ys, s=30, color=BLUE, alpha=0.7)
    a.plot([i - 0.3, i + 0.3], [np.median(ys)] * 2, color=ORANGE, lw=3)
a.axhline(0, color=GREY, lw=1); a.axhspan(-0.3, 0.3, color="#e8f1ea", zorder=0)
a.set_xticks(range(4)); a.set_xticklabels(list(names.values()), fontsize=9, rotation=12); a.set_ylabel("model minus mark (m)")
a.set_title("B  Misses are one level per town", loc="left", weight="bold")
a.text(0, -0.2, f"per-town offset wins: spread {B['sd_before']:.2f} → {B['sd_after']:.2f} m; inside a town, little is left", transform=a.transAxes, fontsize=9.5)
# C
C = r["C_round2_gauges"]; a = ax[2]
lab = ["Lumber @ Boardman", "Little Sioux @ Linn Grove", "Meramec @ Eureka", "Lumber box exit"]
imp = [q["implied_start_error_m"] for q in C]; dep = [q["start_depth_m"] for q in C]; miss = [q["miss_m"] for q in C]
y = np.arange(4)
a.barh(y + 0.2, imp, height=0.38, color=RED, label="far-end error needed to explain the miss")
a.barh(y - 0.2, [-v for v in dep], height=0.38, color=GREY, label="whole normal depth there (most it could be wrong)")
for i in range(4): a.text(0.3, i, f"miss\n{miss[i]:+.2f} m", va="center", ha="left", fontsize=9, color=INK)
a.set_yticks(y); a.set_yticklabels(lab, fontsize=9); a.set_xlim(-14, 3.2); a.set_xlabel("metres"); a.legend(frameon=False, fontsize=8.5, loc="upper left", bbox_to_anchor=(0, -0.1))
a.set_title("C  Round 2: the far end can't explain it", loc="left", weight="bold")
fig.text(0.05, 0.95, "The edge level reaches the houses almost whole, and round 2's long reach runs low along its whole length", fontsize=15, weight="bold", color=INK)
fig.text(0.05, 0.895, "Compressor protocol 18 on committed flood results (post hoc, spent data: a lead, not a result). Lead: the reach's floodplain roughness (0.06 for every bank) is about half what forest and wetland take (0.12).", fontsize=10.5, color=MUTED)
fig.savefig("/mnt/project-files/flood-research/charts/05-compressor-edge.png", dpi=160)

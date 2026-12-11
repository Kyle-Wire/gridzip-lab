"""Protocol 45G A1 charts (S4, S5). python physics/rollout45/figures45b.py <outdir>"""
import json, sys, glob
from pathlib import Path
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
ROOT = Path(__file__).resolve().parents[2]; R = ROOT / "results/physics/rollout45"; OUT = Path(sys.argv[1])
BLUE, ORANGE, AQUA, YELLOW, VIOLET, INK, MUTE, GRID = "#257de0", "#f47230", "#00b894", "#f2a600", "#6a4ce2", "#191919", "#666666", "#e6e6e6"
plt.rcParams.update({"font.size": 11, "axes.edgecolor": "#bbbbbb", "axes.labelcolor": INK, "text.color": INK, "xtick.color": MUTE, "ytick.color": MUTE,
                     "axes.spines.top": False, "axes.spines.right": False, "figure.facecolor": "white"})
IN = 1 / 0.0254
S4 = [json.load(open(f)) for f in sorted(glob.glob(str(R / "s4_seed*.json")))]
Z = json.load(open(R / "s4_zero.json")) if (R / "s4_zero.json").exists() else None
if S4:
    arms = ["TF", "PUSH", "NOISE", "FLUX", "FLUX+NOISE"]; nm = {"TF": "Teacher forcing", "PUSH": "Trained on own outputs", "NOISE": "Noise-trained", "FLUX": "Flow form", "FLUX+NOISE": "Flow form + noise"}
    col = {"TF": MUTE, "PUSH": ORANGE, "NOISE": BLUE, "FLUX": AQUA, "FLUX+NOISE": VIOLET}
    fig, axs = plt.subplots(1, 3, figsize=(17, 5.4), gridspec_kw={"width_ratios": [1.5, 1, 1]}); t = np.arange(1, 181) * 0.5
    ax = axs[0]; ends = []
    for a in arms: c = np.mean([s["arms"][a]["curve"] for s in S4], 0) * IN; ax.plot(t, c, color=col[a], lw=2); ends.append((c[-1], a))
    for (v, a), fy in zip(sorted(ends, reverse=True), (0.95, 0.83, 0.71, 0.59, 0.47)):
        ax.plot([1.03, 1.07], [fy, fy], color=col[a], lw=3, transform=ax.transAxes, clip_on=False); ax.text(1.09, fy, f"{nm[a]}: {v:.2f} in at 90 min", transform=ax.transAxes, va="center", fontsize=10)
    if Z: ax.plot(t, np.array(Z["curve"]) * IN, color=INK, lw=1.2, ls=(0, (4, 3))); ax.plot([1.03, 1.07], [0.33, 0.33], color=INK, lw=1.2, ls=(0, (2, 1.5)), transform=ax.transAxes, clip_on=False); ax.text(1.09, 0.33, f"Predicting no water at all: {Z['rmse_90'] * IN:.2f} in", transform=ax.transAxes, va="center", fontsize=10)
    ax.axvspan(0, 60, color="#f3f3f3", zorder=0); ax.text(30, ax.get_ylim()[1] * 0.97, "rain", ha="center", va="top", color=MUTE, fontsize=9); ax.set_xlim(0, 90)
    ax.set_xlabel("Minutes into the storm (one network step = 30 s)"); ax.set_ylabel("Depth error over wet cells, inches"); ax.yaxis.grid(True, color=GRID); ax.set_title("Error through a 90-minute rollout (8 unseen lots)", loc="left", fontsize=12, fontweight="bold")
    for ax, key, lab, ttl in ((axs[1], "peak_rmse", "Error of the peak-depth map, inches", "The report's reading: peak depth"), (axs[2], "vol_90", "Water volume error at 90 min, %", "Keeping the books")):
        k = IN if key == "peak_rmse" else 100
        for i, a in enumerate(arms):
            v = [s["arms"][a][key] * k for s in S4]; cap = 3.4 if key == "peak_rmse" else 120; mid = float(np.median(v)); ax.bar(i, mid, width=0.6, color=col[a], zorder=3)
            inr = [x for x in v if x <= cap]; ax.plot([i] * len(inr), inr, "o", color="white", mec=INK, ms=5, zorder=6)
            if max(v) > cap: ax.plot([i], [cap * 0.9], "^", color="white", mec=INK, ms=6, zorder=6)
            top = max(inr); ax.text(i, top + cap * 0.035, f"{mid:.2f}" if key == "peak_rmse" else f"{mid:.0f}", ha="center", fontsize=10, zorder=7)
            if max(v) > cap: ax.text(i, cap * 0.985, f"one seed: {max(v):.1f} in" if key == "peak_rmse" else f"one seed: {max(v):.0f} %", ha="center", va="top", fontsize=8.5, color=MUTE)
        ax.set_ylim(0, 3.4 if key == "peak_rmse" else 120)
        ax.set_xticks(range(len(arms))); ax.set_xticklabels(["Teacher\nforcing", "Own\noutputs", "Noise", "Flow\nform", "Flow +\nnoise"], fontsize=9); ax.yaxis.grid(True, color=GRID, zorder=0); ax.set_ylabel(lab); ax.set_title(ttl, loc="left", fontsize=12, fontweight="bold")
    if Z: axs[1].axhline(Z["peak_rmse"] * IN, color=INK, lw=1.2, ls=(0, (4, 3)), zorder=5); axs[1].text(-0.42, Z["peak_rmse"] * IN + 0.04, "predicting no water", ha="left", fontsize=9, color=MUTE)
    tp = np.mean([s["arms"]["TF"]["true_peak_mean"] for s in S4]) * IN
    fig.suptitle(f"Sandbox 4: real networks stepping FloodSim's own output on random 48 m lots (bars = middle of {len(S4)} seeds, dots = seeds; true peak depth averages {tp:.1f} in)", x=0.01, ha="left", fontsize=13.5, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 0.99, 0.94)); fig.savefig(OUT / "gen-06-network-rollouts.png", dpi=170, bbox_inches="tight"); print("gen-06")
f5 = R / "s5_scores.json"
if f5.exists():
    D = json.load(open(f5)); places = list(D); NM = {"lakehavasu": "Lake Havasu", "siouxfalls": "Sioux Falls", "coeurdalene": "Coeur d'Alene"}; short = [NM.get(p.split("_")[1], p.split("_")[1].capitalize()) for p in places]
    rows = [("PHOTO", "Photo-only network", MUTE), ("MF hidden", "New network, lidar hidden", BLUE), ("rule stale+coarse", "Round 9 rule on old, coarse lidar", ORANGE), ("MF stale+coarse", "New network on old, coarse lidar", AQUA)]
    fig, ax = plt.subplots(figsize=(13, 5.6)); w = 0.2
    for j, (k, lab, c) in enumerate(rows):
        v = [D[p][k]["tree_iou"] for p in places]; ax.bar(np.arange(len(places)) + (j - 1.5) * w, v, width=w * 0.92, color=c, zorder=3, label=f"{lab} (mean {np.mean(v):.2f})")
    ax.axhline(0.60, color=INK, lw=1, ls=(0, (4, 3))); ax.text(len(places) - 0.45, 0.61, "0.60 pass bar of the nature exams", ha="right", fontsize=9, color=MUTE)
    ax.set_xticks(range(len(places))); ax.set_xticklabels(short); ax.set_ylabel("Tree overlap with the lidar reference (IoU)"); ax.set_ylim(0, 1); ax.yaxis.grid(True, color=GRID, zorder=0)
    ax.legend(frameon=False, ncol=2, loc="upper left", fontsize=10); ax.set_title("Sandbox 5: one network trained with the lidar layer sometimes hidden, six already-spent hard places", loc="left", fontsize=12.5, fontweight="bold")
    fig.text(0.1, -0.02, "1 seed, 10 training places, 3,000 steps (the round 7 net had 44 places and 6,000). 'Old, coarse lidar' is simulated: blurred to 5 m, with 15 % of the area given missing or phantom crowns.", fontsize=9.5, color=MUTE, va="top")
    fig.savefig(OUT / "gen-07-modality-forcing.png", dpi=170, bbox_inches="tight"); print("gen-07")

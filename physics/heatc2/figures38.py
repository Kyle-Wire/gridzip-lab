"""Protocol 38 charts (deg F). python physics/heatc2/figures38.py <p38 out> <chart dir> [soil BO dir] [grass-skin BO dir]"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
src, dst = Path(sys.argv[1]), Path(sys.argv[2]); dst.mkdir(parents=True, exist_ok=True)
C = dict(blue="#257de0", orange="#f47230", aqua="#00b894", grey="#b0b0b0", ink="#191919", ink2="#666666")
plt.rcParams.update({"font.size": 10, "axes.edgecolor": C["ink2"], "xtick.color": C["ink2"], "ytick.color": C["ink2"],
                     "axes.spines.top": False, "axes.spines.right": False, "figure.facecolor": "white"})
F = 1.8
T = pd.read_parquet(src / "p38_sensors.parquet"); R = json.loads((src / "p38_shade.json").read_text())
# 04: NYC mounts. g is (model - obs) per kW/m2 of sun; flip sign so "how much hotter in sun than the model" reads up
ny = T[T.mount.isin(["Street Tree", "Light Pole"])]
fig, ax = plt.subplots(figsize=(7.2, 3.8))
for i, (mnt, col) in enumerate([("Light Pole", C["orange"]), ("Street Tree", C["blue"])]):
    v = -ny[ny.mount == mnt].g.values * F
    jit = np.random.default_rng(0).uniform(-0.18, 0.18, len(v))
    ax.scatter(v, i + jit, s=8, alpha=0.35, color=col, lw=0)
    ax.plot([np.median(v)] * 2, [i - 0.3, i + 0.3], color=C["ink"], lw=2)
    ax.text(np.median(v), i + 0.38, f"median {np.median(v):+.1f} °F", ha="center", fontsize=9, color=C["ink"])
ax.axvline(0, color=C["grey"], lw=1)
ax.set_yticks([0, 1], [f"Light pole (n={int((ny.mount=='Light Pole').sum())})", f"Street tree (n={int((ny.mount=='Street Tree').sum())})"])
ax.set_ylim(-0.6, 1.7); ax.set_xlim(-10, 12)
ax.set_xlabel("how much hotter than the model the sensor runs per 1,000 W/m² of sun (°F)")
ax.set_title("New York: pole-mounted sensors heat in sun far more than tree-mounted ones", loc="left", fontsize=10.5)
fig.text(0.01, 0.01, "Each dot is one sensor (2018 and 2019). Sun response fitted on all summer hours. Spent (DEV) data.", fontsize=7.5, color=C["ink2"])
fig.tight_layout(rect=(0, 0.04, 1, 1)); fig.savefig(dst / "04-nyc-tree-vs-pole.png", dpi=200); plt.close(fig)
# 05: lag. Per network median g1/g0 (sun 2 h earlier vs sun now)
lag = R["A2_lag"]["by_network"]; ks = sorted(lag, key=lag.get)
fig, ax = plt.subplots(figsize=(7.2, 3.8))
ax.barh(range(len(ks)), [lag[k] for k in ks], color=[C["blue"] if lag[k] < 0 else C["orange"] for k in ks], height=0.6)
ax.axvline(0, color=C["ink2"], lw=1); ax.axvline(0.25, color=C["grey"], lw=1, ls="--")
ax.text(0.27, len(ks) - 0.6, "storage would\nsit right of here", fontsize=8, color=C["ink2"], va="top")
ax.set_yticks(range(len(ks)), ks, fontsize=8.5); ax.set_xlim(-1.2, 0.8)
ax.set_xlabel("sun 2 hours ago vs sun now, in each sensor's error (median ratio)")
ax.set_title("The sensors react to sun at once, with no stored-heat lag", loc="left", fontsize=10.5)
fig.text(0.01, 0.01, "Negative: the sensor jumps with the sun and the model catches up later. A sunlit street that stores heat would lag (positive).", fontsize=7.2, color=C["ink2"])
fig.tight_layout(rect=(0, 0.04, 1, 1)); fig.savefig(dst / "05-no-storage-lag.png", dpi=200); plt.close(fig)
# 06: BO steps, soil knobs (argv[3]) and, if given, the grass-skin knob (argv[4]); step 0 of the soil BO = 0.7.0
def _load(W):
    return [json.loads(p.read_text()) for p in sorted((Path(W) / "runs").glob("*/score.json"))]
if len(sys.argv) > 3:
    sets = [("Soil water (field capacity, wilting point)", _load(sys.argv[3]), lambda x: f"{x[0]:.2f}\n{x[1]:.2f}")]
    if len(sys.argv) > 4: sets.append(("Sun on the station node (grass skin, W/m²K)", _load(sys.argv[4]), lambda x: f"{x[0]:.0f}"))
    base = sets[0][1][0]["rmse"] * F
    fig, axs = plt.subplots(1, len(sets), figsize=(4.0 * len(sets), 3.9), sharey=True, squeeze=False)
    for ax, (name, S, lab) in zip(axs[0], sets):
        for i, s in enumerate(S):
            off = name.startswith("Soil") and i == 0
            ax.scatter(i, s["rmse"] * F, s=46, color=C["grey"] if off else C["blue"], zorder=3)
            ax.text(i, s["rmse"] * F + 0.014, lab(s["x"]), ha="center", fontsize=6.5, color=C["ink2"])
        ax.axhline(base, color=C["grey"], lw=1); ax.axhline(base - 0.05 * F, color=C["orange"], lw=1, ls="--")
        ax.text(-0.5, base - 0.006, "0.7.0 as shipped", fontsize=7.5, color=C["ink2"], ha="left", va="top")
        ax.text(len(S) - 0.6, base - 0.05 * F + 0.004, "pass line (0.09 °F better)", fontsize=7.5, color=C["orange"], ha="right", va="bottom")
        ax.set_title(name, loc="left", fontsize=9); ax.set_xlabel("BO try")
        ax.set_xlim(-0.6, max(len(S), 6) - 0.4)
    axs[0][0].set_ylabel("street-air error, 7 cities (°F RMS)")
    fig.suptitle("Two HeatSim switches tuned by BO: hourly street-air error per try (spent data)", x=0.01, ha="left", fontsize=10.5)
    fig.tight_layout(); fig.savefig(dst / "06-bo-switches.png", dpi=200); plt.close(fig)

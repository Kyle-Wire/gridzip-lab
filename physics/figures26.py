"""Figures for Protocol 26 (flood cycle 1 triage). python physics/figures26.py [out_dir]"""
import json, sys
from pathlib import Path
import numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
ROOT = Path(__file__).resolve().parents[1]
d = json.loads((ROOT / "results/physics/flood_triage_p26.json").read_text())
out = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "physics/figures"
BLUE, ORANGE, INK, INK2, GRID = "#257de0", "#f47230", "#191919", "#666666", "#e7e7e7"
plt.rcParams.update({"font.size": 10, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2})
fig, ax = plt.subplots(1, 3, figsize=(15, 4.8), dpi=150)
rows = [r for r in d["A_rows"] if r["a9_good"]]
S = np.array([r["S"] for r in rows]) * 1000; r = np.array([r["r"] for r in rows])
a = ax[0]; a.axhline(0, color=INK2, lw=1); a.axhspan(-0.3, 0.3, color=GRID, zorder=0)
a.scatter(S, r, s=36, color=BLUE, edgecolor="white", lw=1.5, zorder=3)
a.set_xscale("log"); a.set_xlabel("reach slope (m per km)"); a.set_ylabel("measured − model level (m)")
a.set_title(f"A. Gauge pairs E7–E9, surveyed datums (n {len(rows)})\nno term pays: slope, Jarrett n, bed, walls, overtopping", loc="left", fontsize=10, color=INK)
a.text(0.02, 0.03, "grey band: ±0.30 m pass rule", transform=a.transAxes, color=INK2, fontsize=8)
B = d["B_rows"]; A = np.array([b["areaKm2"] for b in B]); q = np.array([b["q2"] for b in B]); x = np.log(q / A)
for k, (key, title) in enumerate([("rD", "B. Channel depth / Bieger curve (BED-1, 91 gauges)"), ("rW", "C. Channel width / Bieger curve")]):
    a = ax[k + 1]; y = np.array([b[key] for b in B])
    a.axhline(1, color=INK2, lw=1); a.scatter(q / A, y, s=36, color=BLUE, edgecolor="white", lw=1.5, zorder=3, label="gauge (measured near Q2)")
    med = float(np.median(y)); a.axhline(med, color=INK2, ls="--", lw=1.2); a.text(0.055, med * 1.06, f"one national scale ×{med:.2f}", color=INK2, fontsize=8)
    xs = np.linspace(x.min(), x.max(), 50)
    if key == "rD":
        c = np.linalg.lstsq(np.column_stack([np.ones_like(x), x]), np.log(y), rcond=None)[0]; ys = np.exp(c[0] + c[1] * xs)
        a.plot(np.exp(xs), ys, color=ORANGE, lw=2, label=f"fit: ×{np.exp(c[0]):.2f}·(Q2/A)^{c[1]:.2f}")
    else:
        X = np.column_stack([np.ones_like(x), np.log(A), x]); c = np.linalg.lstsq(X, np.log(y), rcond=None)[0]
        ys = np.exp(c[0] + c[1] * np.log(np.median(A)) + c[2] * xs)
        a.plot(np.exp(xs), ys, color=ORANGE, lw=2, label=f"fit at median area: ×e^{c[0]:.2f}·A^{c[1]:.2f}·(Q2/A)^{c[2]:.2f}")
    a.set_xscale("log"); a.set_yscale("log"); a.set_xlabel("Q2 per km² of basin (m³/s/km²)"); a.set_ylabel("measured / curve")
    a.set_title(title + "\nlead (5/5 folds): wetter basins cut bigger channels", loc="left", fontsize=10, color=INK)
    a.legend(frameon=False, fontsize=8, loc="upper left")
for a in ax:
    a.grid(color=GRID, lw=0.6); a.set_axisbelow(True); [a.spines[s].set_visible(False) for s in ("top", "right")]
fig.suptitle("Flood cycle 1 triage (Protocol 26, DEV data only): the bed prior is the lead, not roughness", x=0.01, ha="left", fontsize=12, color=INK)
fig.tight_layout(); out.mkdir(parents=True, exist_ok=True); fig.savefig(out / "p26_triage.png", facecolor="white"); print(out / "p26_triage.png")

"""Chart for ground_noise_units.json: each station's miss against the noise PR 59 assumed and the rate noise its own series supports."""
import json
from pathlib import Path
import numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
ROOT = Path(__file__).resolve().parents[1]
d = json.loads((ROOT / "results/physics/ground_noise_units.json").read_text())["six_sites_with_Seattle"]
rows = sorted(d["rows"], key=lambda r: (r["site"], r["miss"]))
x = np.arange(len(rows)); miss = np.array([r["miss"] for r in rows])
pr = np.array([r["pr59_sigma"] for r in rows]); ar = np.array([r["diff_ar1"] for r in rows])
fig, ax = plt.subplots(figsize=(13, 5.6), dpi=150)
ax.fill_between(x, -2 * pr, 2 * pr, step="mid", color="#d9d9d9", label="±2σ PR 59 used (per-date scatter read as mm/yr)")
ax.fill_between(x, -2 * ar, 2 * ar, step="mid", color="#7fa7d9", label="±2σ rate noise from each station's own series (correlated dates)")
out = np.abs(miss) > 2 * ar
ax.scatter(x[~out], miss[~out], s=28, color="#1b3a6b", zorder=3, label="InSAR − GPS rate, site median removed (inside)")
ax.scatter(x[out], miss[out], s=34, color="#c0392b", zorder=3, label="outside the rate noise")
ax.axhline(0, color="#555", lw=0.8)
sites = [r["site"] for r in rows]; edges = [i for i in range(1, len(rows)) if sites[i] != sites[i - 1]]
for e in edges: ax.axvline(e - 0.5, color="#999", lw=0.6, ls=":")
for s in dict.fromkeys(sites):
    idx = [i for i, v in enumerate(sites) if v == s]; ax.text(np.mean(idx), 15.5, s, ha="center", fontsize=9, color="#333")
for i, r in enumerate(rows):
    if out[i] and abs(r["miss"]) > 4: ax.annotate(r["station"], (i, r["miss"]), xytext=(3, 3), textcoords="offset points", fontsize=7, color="#c0392b")
ax.set_ylim(-17, 17); ax.set_xticks([]); ax.set_ylabel("mm/yr (along the radar's line of sight)")
b = d["budget"]
ax.set_title(f"Ground: the miss against GPS is NOT explained by noise once noise is in the right units\n"
             f"{d['n']} stations, 6 spent sites. RMS miss {d['rms_miss']:.1f} mm/yr; noise alone would give {b['diff_ar1']['rms_expected']:.1f} "
             f"(PR 59's reading gave {b['pr59_sigma']['rms_expected']:.1f})", fontsize=11, loc="left")
ax.legend(loc="lower left", fontsize=8, frameon=False, ncol=2)
ax.text(0.995, 0.01, "Data: spent DEV sites only (no look). Noise bands exclude site-wide errors (removed with the median).",
        transform=ax.transAxes, ha="right", va="bottom", fontsize=7, color="#666")
fig.tight_layout(); p = ROOT / "physics/figures/ground_noise_units.png"; p.parent.mkdir(exist_ok=True); fig.savefig(p); print(p)

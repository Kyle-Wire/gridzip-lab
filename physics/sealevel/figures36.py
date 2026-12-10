"""Protocol 36 figure. python physics/sealevel/figures36.py"""
import json
from pathlib import Path
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
ROOT = Path(__file__).resolve().parents[2]
S = json.load(open(ROOT / "results/physics/sealevel_dev_score.json"))["stations"]
C = json.load(open(ROOT / "results/physics/sealevel_compressor.json"))
IN = 39.3701; INK, RED, BLUE, GREY = "#1b2a33", "#c0392b", "#2c6fa3", "#9aa5ab"
fig, ax = plt.subplots(1, 3, figsize=(17, 6), facecolor="white")
a = ax[0]
for s in S:
    A = s["annual"]; b0, b1 = s["s2"]["base"]; rb = np.mean([q["mhhw"] - q["msl"] for q in A if b0 <= q["y"] <= b1])
    ys = [q["y"] for q in A]; v = [(q["mhhw"] - q["msl"] - rb) * IN for q in A]
    hot = s["id"] in ("8545240", "9414290")
    a.plot(ys, v, color=RED if s["id"] == "8545240" else BLUE if hot else GREY, lw=2 if hot else 0.9, zorder=3 if hot else 1,
           label=s["name"].split(",")[0] if hot else None)
a.plot([], [], color=GREY, label="8 other practice gauges"); a.axhline(0, color=INK, lw=1)
a.set_xlim(1960, 2026); a.set_ylim(-2.2, 2.6); a.set_ylabel("high tide minus mean sea, change since the gauge's first years (inches)"); a.legend(fontsize=8, loc="upper left")
a.set_title("What FloodSim assumes stays flat: the tide's height above the mean sea\nyear-to-year scatter 0.5 in; nothing beats chance (null p %.1f)" % C["range"]["null_p"], fontsize=10.5, loc="left", color=INK)
a = ax[1]
for s in S:
    if s["id"] != "8545240": continue
    A = s["annual"]; b0, b1 = s["s2"]["base"]; mb = np.mean([q["msl"] for q in A if b0 <= q["y"] <= b1]); rb = np.mean([q["mhhw"] - q["msl"] for q in A if b0 <= q["y"] <= b1])
    x = [(q["msl"] - mb) * IN for q in A]; v = [(q["mhhw"] - q["msl"] - rb) * IN for q in A]
    sc = a.scatter(x, v, c=[q["y"] for q in A], cmap="viridis", s=40); plt.colorbar(sc, ax=a, label="year")
    k = C["range"]["coef"].get("estuary_depth_gain", 0); xx = np.array([min(x), max(x)]); a.plot(xx, k * xx, color=RED, label="lead, not proven: +%.2f in of extra high tide per inch of sea rise" % k)
a.axhline(0, color=INK, lw=1); a.set_xlabel("Philadelphia: year's mean sea level above 1990-2007 (inches)"); a.set_ylabel("extra high-tide height (inches)"); a.legend(fontsize=8, loc="upper left")
a.set_title("The one lead: Philadelphia's tide range grows with the sea\n36 years only; fails the null and does not carry to other gauges", fontsize=10.5, loc="left", color=INK)
a = ax[2]; F = C["days"]["fitted"]; pred = {}; 
for s in S:
    if "years" not in s["s3"]: continue
    a.scatter([q["pred"] for q in s["s3"]["years"]], [q["obs"] for q in s["s3"]["years"]], s=14, color=RED if s["id"] == "8545240" else GREY, zorder=3 if s["id"] == "8545240" else 1, label="Philadelphia" if s["id"] == "8545240" else None)
a.plot([0, 30], [0, 30], color=INK, lw=1); a.scatter([], [], s=14, color=GREY, label="other practice gauges")
a.set_xlim(-0.5, 30); a.set_ylim(-0.5, 30); a.set_xlabel("predicted flood days that year: old tides lifted to that year's sea level"); a.set_ylabel("measured flood days that year"); a.legend(fontsize=8, loc="upper left")
a.set_title("Flood days, one dot per gauge-year (latest 19 years)\nno term named: the scatter is storm chance, not a missing piece", fontsize=10.5, loc="left", color=INK)
for a in ax: a.set_facecolor("white"); a.spines[["top", "right"]].set_visible(False)
fig.suptitle("Compressor on the sea-level misses (Protocol 36, 10 practice tide gauges): it names nothing with confidence", fontsize=13, x=0.01, ha="left", color=INK)
fig.text(0.01, 0.01, "Data: NOAA CO-OPS monthly means and hourly heights (public domain). 729 gauge-years (left), 189 (right). A term is named only if it saves more bits than 19 shuffled searches.", fontsize=8, color=INK)
fig.tight_layout(rect=(0, 0.03, 1, 0.95)); out = ROOT / "physics/figures/p36_sealevel.png"; fig.savefig(out, dpi=140, facecolor="white"); print(out)

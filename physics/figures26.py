"""Protocol 26 figures: station misses over the five spent sites, sites under today's rules, the ring lead.
    python -m physics.figures26 <outdir>
Written fresh for SPARC / gridzip-lab."""
import json, sys
from pathlib import Path
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
R = json.load(open(ROOT / "results/physics/ground_triage26.json"))
OUT = Path(sys.argv[1] if len(sys.argv) > 1 else ROOT / "physics/figures")
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
BLUE, ORANGE, VIOLET, GREY = "#257de0", "#f47230", "#6a4ce2", "#9a9a9a"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "axes.edgecolor": GRID, "axes.labelcolor": INK2,
                     "xtick.color": INK2, "ytick.color": INK2, "figure.facecolor": "white", "axes.facecolor": "white"})
SITES = ["Pawnee", "Las Vegas", "Houston", "Long Beach", "San Francisco"]
rows = [r for r in R["stations"] if r["usable"]]
for r in rows:   # 200 m-mean residual, same centring, for the hollow marker
    pass

def cause(r):
    if r["mount"] and r["station"] == "NETP": return "mount", GREY
    if r["gnss_gap"] >= 0.3: return "gappy GPS (30 %+ of radar dates missing)", ORANGE
    return "other", BLUE

# ---- figure 1: station misses
fig, ax = plt.subplots(figsize=(10, 9.2))
y = 0; ticks, labels = [], []
for s in SITES:
    rs = [r for r in rows if r["site"] == s]
    ax.text(-15.6, y - 0.1, s, fontsize=11, fontweight="bold", color=INK, va="center")
    y -= 1
    for r in rs:
        lab, col = cause(r)
        ax.plot([r["r"]], [y], "o", ms=8, color=col, mec="white", mew=1.5, zorder=3)
        ticks.append(y); labels.append(r["station"] + (" (piece " + r["piece"] + ")" if s == "San Francisco" else ""))
        if abs(r["r"]) >= 2.4 or r["station"] in ("NETP",):
            note = {"NETP": "on a borehole extensometer (A6 drops it)", "OK05": "GPS on 57 of 127 dates; 100 m vs 200 m read differs 2.7",
                    "OK07": "monument drift suspected (part C)", "TXTG": "GPS on 79 of 132 dates",
                    "OK04": "lowest coherence at a station (0.61)", "CSDH": "200 m spot sinks vs its neighbourhood (-1.9)"}.get(r["station"], "")
            right = r["r"] > 0 or r["station"] == "NETP"
            ax.text(r["r"] + (0.35 if right else -0.35), y, note, fontsize=8.5, color=INK2, va="center",
                    ha="left" if right else "right")
        y -= 1
    y -= 0.6
ax.axvspan(-2.5, 2.5, color="#eef4fc", zorder=0)
ax.axvline(0, color=GRID, lw=1, zorder=1)
ax.set_yticks(ticks); ax.set_yticklabels(labels, fontsize=8.5)
ax.set_xlim(-16, 15); ax.set_xlabel("station miss: radar minus GPS rate, relative to its site's median (mm/yr, line of sight)")
ax.grid(axis="x", color=GRID, lw=0.6); ax.set_axisbelow(True)
for sp in ("top", "right", "left"): ax.spines[sp].set_visible(False)
ax.text(-8, ticks[-1] - 1.6, "±2.5 mm/yr band: two stations each inside it keep a pair under\nOPERA's 5 mm/yr pair limit",
        fontsize=8.5, color=INK2, ha="center")
from matplotlib.lines import Line2D
ax.legend(handles=[Line2D([], [], marker="o", ls="", color=c, ms=8, label=l) for l, c in
                   (("other", BLUE), ("gappy GPS (30 %+ of radar dates missing)", ORANGE), ("known mount problem", GREY))],
          loc="upper right", frameon=False, fontsize=8.5)
ax.set_title("Ground (InSAR method 2): what is left at the 34 GPS stations of the five spent sites\n"
             "Graded radar reading (median of reliable cells near the station);\n"
             "San Francisco uses the 200 m mean (its graded reads were set aside as bridged)", fontsize=10.5, color=INK, loc="left")
fig.text(0.01, 0.005, "Spent (DEV) data only, report only. Seattle is not shown: its run died before grading, so its GPS comparison is unread. "
         "Protocol 26, gridzip-lab.", fontsize=7.5, color=INK2)
fig.tight_layout(rect=(0, 0.02, 1, 1)); fig.savefig(OUT / "p26_station_misses.png", dpi=170); plt.close(fig)

# ---- figure 2: sites under today's rules
cols = ["GPS pairs (OPERA VA1)", "noise row (OPERA VA2)", "error bars (calibration)", "bridges across water", "GPS pair A12 (CHI)"]
P, F, M, N = "pass", "fail", "marginal", "n/a"
T = {"Pawnee": [(F, "3/5 and 3/5 under 5 mm/yr\n(rmse 4.8)"), (P, "4.5 (cells coh ≥ 0.7)"), (P, "6/6"), (N, "OK02 bridged, labelled"), (N, "")],
     "Las Vegas": [(P, "21/21"), (P, "2.0"), (P, "7/7"), (N, "no bridged ground"), (P, "1.54 vs 1.64")],
     "Houston": [(P, "21/21 bins pass\n(NETP out, A6)"), (F, "6.1: real subsidence,\nno public mask set"), (M, "6/7"), (N, "none at stations"), (P, "1.15 vs 2.75")],
     "Long Beach": [(P, "28/28"), (P, "4.0 after fake-coherence\nfix (post hoc)"), (P, "8/8"), (N, "none at stations"), (P, "~0.6 over radar dates\n(post hoc)")],
     "San Francisco": [(P, "6/6 within the SF piece"), (P, "2.3"), (F, "2/4: CADY, UCSF out\neven with the offset term"), (P, "9/9 across the bay"), (P, "-0.5 vs 1.6")]}
CC = {P: "#d7eedc", F: "#fbd9d0", M: "#fdeccc", N: "#f1f1f1"}
fig, ax = plt.subplots(figsize=(12.5, 4.6)); ax.axis("off")
for j, c in enumerate(cols): ax.text(1.6 + j * 2.1 + 1.0, 5.55, c, ha="center", va="center", fontsize=9.5, fontweight="bold", color=INK)
for i, s in enumerate(SITES):
    yy = 4.8 - i
    ax.text(0.05, yy, s, va="center", fontsize=10, fontweight="bold", color=INK)
    for j, (g, txt) in enumerate(T[s]):
        x0 = 1.6 + j * 2.1
        ax.add_patch(plt.Rectangle((x0 + 0.03, yy - 0.45), 2.04, 0.9, color=CC[g], ec="white", lw=2))
        ax.text(x0 + 1.05, yy + 0.18, g.upper() if g != N else "-", ha="center", va="center", fontsize=8.5, fontweight="bold", color=INK)
        ax.text(x0 + 1.05, yy - 0.17, txt, ha="center", va="center", fontsize=7.3, color=INK2)
ax.set_xlim(0, 12.2); ax.set_ylim(-0.4, 6)
ax.set_title("The five spent ground sites under today's rules (method 2, our own processing)", loc="left", fontsize=11, color=INK)
fig.text(0.01, 0.01, "Regrade, report only: Pawnee and Houston VA1 from Protocol 26; noise row from data/insar_m2/noise_variants and FINDINGS-13 J; "
         "San Francisco under the bay rule (PR 25) and offset term (PR 26), part K. Grades of record stay as graded.", fontsize=7.3, color=INK2)
fig.tight_layout(rect=(0, 0.03, 1, 1)); fig.savefig(OUT / "p26_sites_today.png", dpi=170); plt.close(fig)

# ---- figure 3: the ring lead
u = [r for r in rows if r["station"] != "NETP"]
x = np.array([r["ring_signed"] for r in u]); yv = np.array([r["r"] for r in u])
fig, ax = plt.subplots(figsize=(7.2, 5.2))
ax.axhline(0, color=GRID, lw=1); ax.axvline(0, color=GRID, lw=1)
ax.plot(x, yv, "o", ms=8, color=BLUE, mec="white", mew=1.5, zorder=3)
b = np.polyfit(x, yv, 1); xx = np.linspace(x.min(), x.max(), 10); ax.plot(xx, np.polyval(b, xx), color=INK2, lw=1.5, ls="--")
for r in u:
    if abs(r["r"]) > 2.3 or abs(r["ring_signed"]) > 2: ax.annotate(r["station"], (r["ring_signed"], r["r"]), xytext=(5, 4), textcoords="offset points", fontsize=8, color=INK2)
ax.set_xlabel("radar at the station's 200 m spot minus its 0.2-1 km neighbourhood (mm/yr)")
ax.set_ylabel("station miss (mm/yr)")
for sp in ("top", "right"): ax.spines[sp].set_visible(False)
ax.set_title("A lead, not a finding: misses follow how the station's spot differs\nfrom its neighbourhood "
             f"(r = {np.corrcoef(x, yv)[0,1]:.2f}, within-site shuffle p = 0.003, 33 stations, NETP out)", loc="left", fontsize=10, color=INK)
fig.text(0.01, 0.01, "The compressor did NOT name it (bootstrap 0.23, null p 1.0): at 33 stations it saves too few bits. Spent data, report only.",
         fontsize=7.5, color=INK2)
fig.tight_layout(rect=(0, 0.03, 1, 1)); fig.savefig(OUT / "p26_ring_lead.png", dpi=170); plt.close(fig)
print("ok")

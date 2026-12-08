"""BR4-A1 (Seattle, cycle 1 held-out look, 8 Dec 2026): station offsets radar minus GNSS, from the committed table.
Simple whole-window rates; the graded rows use double-differenced series (bridge row 19 of 28 under 5 mm/yr)."""
import csv
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

S = list(csv.DictReader(open("data/insar_br4/br4_a1_stations.csv")))
S.sort(key=lambda r: (r["piece"], float(r["lon"])))
names = [r["station"] for r in S]
off = [float(r["radar_los_rate_100m_mm_yr"]) - float(r["gnss_los_rate_mm_yr"]) for r in S]
sig = [float(r["radar_sigma_stated_mm_yr"]) for r in S]
col = ["#2a6f97" if r["piece"] == "0" else "#d08c2c" for r in S]
fig, ax = plt.subplots(figsize=(10, 5.2), dpi=150)
ax.axhspan(-2.5, 2.5, color="#eeeeee", zorder=0)
ax.axhline(0, color="#888888", lw=1)
for i, (o, s, c) in enumerate(zip(off, sig, col)):
    ax.bar(i, o, color=c, width=0.6, zorder=2)
    ax.errorbar(i, o, yerr=min(s, 14), fmt="none", ecolor="#555555", lw=1, capsize=3, zorder=3)
    if s > 14:
        ax.annotate(f"stated 1σ {s:.0f}", (i, o + (14 if o >= 0 else -14)), ha="center",
                    va="bottom" if o >= 0 else "top", fontsize=7, color="#555555")
    ax.text(i, o + (0.4 if o >= 0 else -0.4), f"{o:+.1f}", ha="center", va="bottom" if o >= 0 else "top", fontsize=8)
ax.set_xticks(range(len(names)), names)
ax.set_ylabel("radar minus GPS rate (mm/yr, line of sight)")
ax.set_ylim(-20, 20)
ax.text(2.5, 17.5, "East of the Sound (reference piece)\nall six within ±2.2", ha="center", fontsize=9, color="#2a6f97")
ax.text(8.0, 17.5, "Kitsap (one bridged region)\nspread −10.7 to +7.4", ha="center", fontsize=9, color="#d08c2c")
ax.axvline(5.5, color="#bbbbbb", lw=1, ls="--")
ax.set_title("Seattle held-out look (BR4-A1, 8 Dec 2026): the misses sit inside Kitsap, not in one bridge offset",
             fontsize=10)
fig.text(0.01, 0.01, "Simple whole-window rates per station at 100 m; grey band = ±2.5. The graded bridge row uses "
         "double-differenced series and scores 19 of 28 cross-water pairs under 5 mm/yr (68 % needed): FAIL by one pair.\n"
         "A single wrong bridge would shift all five Kitsap bars together; instead they scatter, so the problem is the "
         "Kitsap readings (P426, UFDA, KTBW sit on cells whose own stated 1σ is 17 mm/yr).", fontsize=7, color="#444444")
fig.tight_layout(rect=(0, 0.06, 1, 1))
fig.savefig(sys.argv[1] if len(sys.argv) > 1 else "results/physics/br4_station_offsets.png")

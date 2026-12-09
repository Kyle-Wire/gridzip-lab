"""Protocol 31 charts (deg F). python physics/heatc2/figures31.py <p31 out dir> <chart dir>"""
import json, sys
from pathlib import Path
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
src, dst = Path(sys.argv[1]), Path(sys.argv[2]); dst.mkdir(parents=True, exist_ok=True)
C = dict(blue="#257de0", orange="#f47230", aqua="#00b894", grey="#b0b0b0", ink="#191919", ink2="#666666")
plt.rcParams.update({"font.size": 10, "axes.edgecolor": C["ink2"], "axes.labelcolor": C["ink"], "xtick.color": C["ink2"], "ytick.color": C["ink2"],
                     "axes.spines.top": False, "axes.spines.right": False, "figure.facecolor": "white"})
F = 1.8
# 1 budget
b = json.loads((src / "p31_budget.json").read_text())["mean_square_K2"]
order = [("sensor", "Sensor to sensor, same hour\n(siting, shade, sun on the sensor)"), ("weather", "City-wide, hour to hour\n(weather the model misses)"),
         ("shape", "City-wide, time of day\n(daily cycle shape)"), ("level", "City-wide, whole season\n(one fixed offset)")]
tot = sum(b.values()); fig, ax = plt.subplots(figsize=(7.2, 3.6))
for i, (k, lab) in enumerate(order):
    sh = b[k] / tot; ax.barh(i, sh * 100, color=C["blue"] if i == 0 else C["grey"], height=0.6)
    ax.text(sh * 100 + 1, i, f"{sh*100:.0f} %   (±{np.sqrt(b[k])*F:.1f} °F on its own)", va="center", color=C["ink"])
ax.set_yticks(range(4), [l for _, l in order]); ax.invert_yaxis(); ax.set_xlim(0, 75); ax.set_xlabel("share of squared error (%)")
ax.set_title(f"HeatSim street-air error by source (total ±{np.sqrt(tot)*F:.1f} °F RMS)", loc="left", fontsize=11)
fig.text(0.01, 0.01, "13 street networks (12 Europe + New York 2018-19), summer hours, station level as shipped. Spent (DEV) data.", fontsize=8, color=C["ink2"])
fig.tight_layout(rect=(0, 0.04, 1, 1)); fig.savefig(dst / "01-error-budget.png", dpi=200); plt.close(fig)
# 2 what each idea buys
s = json.loads((src / "p31.json").read_text()); sn = json.loads((src / "p31_sensor.json").read_text())
rows = [("City-wide hourly miss: Protocol 27 terms\n(sun, sun timing, night layer, waste-heat shape)", s["R1_A"]["sd_K"], s["R1_B"]["sd_K"], True),
        ("+ 12 research terms (longwave, sensor shields,\nsoil, rain, weekends, heat-wave memory...)", s["R1_B"]["sd_K"], s["R1_B"]["sd_after_K"], False),
        ("Daily peak miss: sun + heat-wave memory", s["R3"]["sd_K"], s["R3"]["sd_after_K"], True),
        ("Sensor-to-sensor spread: each sensor's\nown response to sunlight (learned odd days)", sn["sd_dep_K"], sn["night_offset+day_offset+sun_gain"]["sd_after"], True)]
fig, ax = plt.subplots(figsize=(7.2, 4.0))
for i, (lab, a, z, named) in enumerate(rows):
    ax.plot([a * F, z * F], [i, i], color=C["grey"], lw=2, zorder=1)
    ax.scatter([a * F], [i], s=60, color=C["grey"], zorder=2); ax.scatter([z * F], [i], s=60, color=C["blue"] if named else C["orange"], zorder=3)
    ax.text(max(a, z) * F + 0.08, i, f"{a*F:.2f} → {z*F:.2f} °F" + ("" if named else "  (doesn't carry to new cities)"), va="center", fontsize=9, color=C["ink"])
ax.set_yticks(range(len(rows)), [r[0] for r in rows], fontsize=8.5); ax.invert_yaxis(); ax.set_xlim(0.6, 3.4)
ax.set_xlabel("error spread (°F, 1 sd); grey dot = before, coloured = after")
ax.set_title("How much each idea shrinks HeatSim's street-air error", loc="left", fontsize=11)
fig.text(0.01, 0.01, "Blue: transfers to 9+ of 13 left-out networks (or out-of-sample days). Orange: fits but fails the transfer rule. Spent data.", fontsize=7.5, color=C["ink2"])
fig.tight_layout(rect=(0, 0.04, 1, 1)); fig.savefig(dst / "02-what-each-idea-buys.png", dpi=200); plt.close(fig)
# 3 per network
bn = sn["by_network"]; ks = sorted(bn, key=bn.get)
fig, ax = plt.subplots(figsize=(7.2, 3.8)); ax.barh(range(len(ks)), [bn[k] * 100 for k in ks], color=C["blue"], height=0.6)
for i, k in enumerate(ks): ax.text(bn[k] * 100 + 1, i, f"{bn[k]*100:.0f} %", va="center", fontsize=8, color=C["ink"])
ax.set_yticks(range(len(ks)), ks, fontsize=8.5); ax.set_xlim(0, 100); ax.set_xlabel("share of sensor-to-sensor spread explained on held-out (even) days (%)")
ax.set_title("Each sensor's own sun response explains much of the spread, in every network", loc="left", fontsize=10.5)
fig.text(0.01, 0.01, "Per sensor: night offset, day offset, gain on sunlight, gain on sun/wind; fitted on odd days only. Can't yet say how much is shade vs sensor radiation error.", fontsize=7, color=C["ink2"])
fig.tight_layout(rect=(0, 0.04, 1, 1)); fig.savefig(dst / "03-sensor-sun-response.png", dpi=200); plt.close(fig)

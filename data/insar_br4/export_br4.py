"""BR4-A1 (Seattle / Puget Sound) outputs for gridzip-lab data/insar_br4: the station table and the bridged-region map.

python -I export_br4.py <project dir> <out dir>

Read-only on the project. Uses only what the harness already wrote (validation.json) and the pipeline's bridged
layer (mintpy/geo/geo_bridged.h5). Computes no new comparison: no grade, no row, no radius reading.
"""
import csv
import json
import sys
from pathlib import Path

import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

P, OUT = Path(sys.argv[1]), Path(sys.argv[2])
OUT.mkdir(parents=True, exist_ok=True)
V = json.loads((P / "validation/protocol_BR4_BR4-A/validation.json").read_text())
L = V["detail"]["los"]
st = V["parameters"]["stations"]
comp = L["components"]
rates = {r["station"]: r for r in L["rates"]["rows"]}

rows = []
for s in st:
    r = rates.get(s, {})
    rows.append({"station": s, "piece": comp.get(s), "lat": st[s]["lat"], "lon": st[s]["lon"],
                 "radar_los_rate_100m_mm_yr": r.get("insar"), "radar_sigma_stated_mm_yr": r.get("s_stated"),
                 "gnss_los_rate_mm_yr": r.get("gnss"), "gnss_sigma_mm_yr": r.get("s_gnss"),
                 "rate_model": r.get("rate")})
with open(OUT / "br4_a1_stations.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)

pairs = [{"pair": p["pair"], "pieces": f"{comp[p['i']]}/{comp[p['j']]}", "epochs": p["epochs"],
          "radar_dd_mm_yr": p["insar"].get("linear"), "gnss_dd_mm_yr": p["gnss"].get("linear"),
          "residual_mm_yr": p["error"].get("linear")} for p in L["dd"]["pairs"]]
b = V["rows"]["bridge"]
table = {
    "run": "BR4-A1 (protocol BR4 amendment A1, insar_pipeline 5b73bbf / code 186060f2b335)",
    "stations": rows,
    "within_piece_pairs": pairs,
    "bridge": {k: b.get(k) for k in ("grade", "why", "limit_mm_yr", "share", "pairs_beyond_km")}
              | {"piece_pairs": b.get("piece_pairs")},
    "by_radius_m": {"100": {k: V["rows"][k].get("metrics") for k in V["verdict"]["rows"]}}
                   | {r: {k: v.get("metrics") for k, v in d["rows"].items() if k in V["verdict"]["rows"]}
                      for r, d in V["radius_readings"]["by_radius"].items()},
    "not_in_validation_json": "per-station radar rates at 200 m and 300 m, and per-pair residuals of the 28 "
                              "cross-piece (bridge) pairs: the harness keeps only their row metrics, and they are not "
                              "recomputed here (one look).",
}
(OUT / "br4_a1_points.json").write_text(json.dumps(table, indent=1))

with h5py.File(P / "mintpy/geo/geo_bridged.h5", "r") as h:
    reg = h["region"][()]
    a = dict(h.attrs)
x0, dx, y0, dy = (float(a[k]) for k in ("X_FIRST", "X_STEP", "Y_FIRST", "Y_STEP"))
ny, nx = reg.shape
k = max(1, int(np.ceil(max(ny, nx) / 1400)))
r = reg[::k, ::k]
r = np.where(np.isfinite(r), r, -1)
ext = [x0, x0 + dx * nx, y0 + dy * ny, y0]
# region (analysis/bridged.py): 0 the reference's component, 1..k bridged regions by size,
# -2 a bridged region too small to number, -1 no data
from matplotlib.colors import ListedColormap, BoundaryNorm
kmax = int(np.nanmax(r))
cols = ["#000000", "#ffffff", "#c8c8c8"] + [plt.get_cmap("tab20")(i % 20) for i in range(kmax)]   # -2, -1, 0, 1..k
show = r
cm = ListedColormap(cols)
norm = BoundaryNorm(np.arange(-2.5, kmax + 1.5), cm.N)
fig, ax = plt.subplots(figsize=(8, 6.4), dpi=150)
im = ax.imshow(show, extent=ext, cmap=cm, norm=norm, interpolation="nearest",
               aspect=1 / np.cos(np.radians(47.6)))
cb = fig.colorbar(im, ax=ax, shrink=0.8, ticks=range(-2, kmax + 1))
cb.set_label("region: -2 small bridged, -1 no data, 0 reference component (grey), 1-%d bridged" % kmax, fontsize=7)
for s in st:
    c = "#d62728" if comp.get(s) == "0" else "#ffd700"
    ax.plot(float(st[s]["lon"]), float(st[s]["lat"]), "^", ms=9, mec="k", mfc=c)
    ax.annotate(s, (float(st[s]["lon"]), float(st[s]["lat"])), xytext=(4, 4), textcoords="offset points", fontsize=8)
ref = V["product"]["reference"]
ax.plot(float(ref["REF_LON"]), float(ref["REF_LAT"]), "k*", ms=12)
ax.set_title("BR4-A1 Puget Sound: bridged regions, 11 GNSS stations (red piece 0 east, yellow piece 1 Kitsap; * reference)",
             fontsize=8)
ax.set_xlabel("longitude")
ax.set_ylabel("latitude")
fig.tight_layout()
fig.savefig(OUT / "br4_a1_bridged_regions.png")
print("wrote", sorted(p.name for p in OUT.iterdir()))

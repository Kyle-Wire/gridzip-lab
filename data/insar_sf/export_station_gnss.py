"""Each GPS station's GNSS line-of-sight series at the radar's dates, with the land piece it stands on: for the
compressor (report only; gridzip-lab FINDINGS-13 part K, the bay rule). Written 2 Dec 2026, after BR3-A was graded.

python -I export_station_gnss.py <SF project dir> <LB points npz> <out npz>

San Francisco (BR3-A, 6 stations): the harness's own truth, from the every-cell-counted grading
(validation/protocol_BR3_BR3-A_bridged_counted/validation_epochs.csv), so every station has its series. That truth
is NGL IGS20 daily positions, step-corrected (protocol BR3 truth.step_method rate_fit), matched to each radar date
within +-3 days and projected on the station's own LOS vector (the median over its cells). The graded version left
the five bridged stations out, which is why br3_a_points.npz has GNSS for TIBB only.
The land piece: the most common MintPy bridged region (mintpy/geo/geo_bridged.h5) among the cells within 200 m:
"0" is the reference's piece (Marin), "k" bridged region k, as in the run.

Long Beach (BR2-A, 8 stations): the project folder was deleted to make room (Kyle, 1 Dec 2026), so the series is the
one already exported to data/insar_lb/br2_a_points.npz (station_gnss_los_mm: the same harness truth, step-corrected
the same way under protocol BR2). No Long Beach station had a bridged cell within 200 m, so every one is piece "0".
Reads nothing else and changes nothing in either project.
"""
import csv
import sys
from pathlib import Path

import h5py
import numpy as np

P, LB, OUT = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
RADIUS_M = 200.0

# ---- San Francisco
ep = {}
with open(P / "validation" / "protocol_BR3_BR3-A_bridged_counted" / "validation_epochs.csv") as fh:
    for r in csv.DictReader(fh):
        ep.setdefault(r["station"], {})[r["date"]] = r
with h5py.File(P / "mintpy" / "geo" / "geo_timeseries_HRRR_demErr.h5", "r") as f:
    dates = [d.decode() for d in f["date"][:]]
    at = {k: (v.decode() if isinstance(v, bytes) else v) for k, v in f.attrs.items()}
with h5py.File(P / "mintpy" / "geo" / "geo_bridged.h5", "r") as f:
    reg = np.asarray(f["region"][:])
L, W = reg.shape
lat = float(at["Y_FIRST"]) + (np.arange(L) + 0.5) * float(at["Y_STEP"])
lon = float(at["X_FIRST"]) + (np.arange(W) + 0.5) * float(at["X_STEP"])
# station positions: the NGL file the harness cached (its 2nd line ends lat lon height)
pos = {}
for f in sorted((P / "validation" / "protocol_BR3_BR3-A" / "gnss_cache").glob("*/*.tenv3")):
    with open(f) as fh:
        fh.readline()
        row = fh.readline().split()
    pos[f.stem] = (float(row[-3]), float(row[-2]))
names = sorted(ep)
sf = {k: [] for k in ("los", "e", "n", "u", "days", "piece", "cells", "lat", "lon")}
for s in names:
    e = ep[s]
    num = lambda d, c: float(e[d][c]) if d in e and e[d][c] not in ("", "nan") else np.nan   # noqa: E731
    for k, c in (("los", "gnss_los_mm"), ("e", "gnss_e_mm"), ("n", "gnss_n_mm"), ("u", "gnss_u_mm"),
                 ("days", "gnss_days")):
        sf[k].append([num(d, c) for d in dates])
    la, lo = pos[s]
    k_ = 111320.0
    dy = (lat - la)[:, None] * k_
    dx = (lon - lo)[None, :] * k_ * np.cos(np.radians(la))
    near = np.hypot(dy, dx) <= RADIUS_M
    v = reg[near]
    v = v[np.isfinite(v) & (v != -1)]
    if v.size:
        vals, cnt = np.unique(np.rint(v).astype(int), return_counts=True)
        piece = int(vals[np.argmax(cnt)])
        sf["piece"].append("unnumbered" if piece == -2 else str(piece))
    else:
        sf["piece"].append("none")
    sf["cells"].append(int(v.size))
    sf["lat"].append(la)
    sf["lon"].append(lo)

# ---- Long Beach (from the points table already exported; the project is gone)
z = np.load(LB)
lb_br = z["station_bridged_points_200m"]

f32 = lambda x: np.asarray(x, np.float32)   # noqa: E731
np.savez_compressed(
    OUT,
    sf_stations=np.array(names), sf_dates=np.array(dates), sf_lat=f32(sf["lat"]), sf_lon=f32(sf["lon"]),
    sf_gnss_los_mm=f32(sf["los"]), sf_gnss_e_mm=f32(sf["e"]), sf_gnss_n_mm=f32(sf["n"]), sf_gnss_u_mm=f32(sf["u"]),
    sf_gnss_match_days=f32(sf["days"]), sf_piece=np.array(sf["piece"]), sf_piece_cells_200m=np.array(sf["cells"]),
    lb_stations=z["stations"], lb_dates=z["dates"], lb_lat=z["station_lat"], lb_lon=z["station_lon"],
    lb_gnss_los_mm=z["station_gnss_los_mm"],
    lb_piece=np.array(["0" if b == 0 else "bridged" for b in lb_br]),
    note=np.array("GNSS LOS mm (NGL IGS20, step-corrected: rate_fit), matched +-3 days to each radar date, on each "
                  "station's own LOS vector; NaN where no GNSS day was within 3 days. piece: the run's bridged "
                  "region within 200 m ('0' the reference's piece). See export_station_gnss.py."))
print({"sf": dict(zip(names, sf["piece"])), "sf_finite": [int(np.isfinite(r).sum()) for r in sf["los"]],
       "lb": dict(zip(z["stations"].tolist(), ["0" if b == 0 else "bridged" for b in lb_br])),
       "lb_finite": np.isfinite(z["station_gnss_los_mm"]).sum(1).tolist()})

"""G2 (insar_pipeline docs/CYCLE2_PLAN.md, ground cycle 2): is a Seattle station's radar reading local?

python -I g2_ring_check.py <kept dir> <out json>

Read only on the kept BR4-A1 outputs (~/insar_projects/_kept/br4_seattle_A1). For each of the 11 stations:
the median LOS rate of reliable cells (temporal coherence >= 0.4) within 100 m, the median in the 300-1000 m ring,
their difference and cell counts, and the bridged region of the station's cells. Fixed rule (CYCLE2_PLAN G2, the
cycle 1 ring lead of PROTOCOL-26): "local" if |disc - ring| > 3 mm/yr, else "not local". Report only.
LOS rate: geo_velocity.h5 'velocity' (m/yr) x 1000, as export_sea.py and the harness read it; same reference.
"""
import json
import re
import sys
from pathlib import Path

import h5py
import numpy as np

K, OUT = Path(sys.argv[1]), Path(sys.argv[2])
G = K / "mintpy/geo"
VD = K / "validation/protocol_BR4_BR4-A"
FLOOR, R_IN, R0, R1, LIMIT = 0.4, 100.0, 300.0, 1000.0, 3.0

with h5py.File(G / "geo_velocity.h5", "r") as h:
    a = dict(h.attrs)
    x0, dx, y0, dy = (float(a[k]) for k in ("X_FIRST", "X_STEP", "Y_FIRST", "Y_STEP"))
    ny, nx = h["velocity"].shape
V = json.loads((VD / "validation.json").read_text())
stations = V["parameters"]["stations"]
pieces = V["detail"]["los"]["components"]
rates = {r["station"]: r for r in V["detail"]["los"]["rates"]["rows"]}
steps_txt = (VD / "gnss_cache/ngl_steps.txt").read_text().splitlines()
win0, win1 = V["product"]["first"], V["product"]["last"]


def ngl_date(s):          # 22MAY13 -> 20220513
    from datetime import datetime
    return datetime.strptime(s, "%y%b%d").strftime("%Y%m%d")


rows = {}
for s, p in stations.items():
    la, lo = float(p["lat"]), float(p["lon"])
    k = 111320.0
    pad = int(R1 / (abs(dy) * k)) + 3, int(R1 / (abs(dx) * k * np.cos(np.radians(la)))) + 3
    iy, ix = int(round((la - y0) / dy)), int(round((lo - x0) / dx))
    ys, xs = slice(max(0, iy - pad[0]), min(ny, iy + pad[0] + 1)), slice(max(0, ix - pad[1]), min(nx, ix + pad[1] + 1))
    with h5py.File(G / "geo_velocity.h5", "r") as h:
        v = h["velocity"][ys, xs] * 1000.0
    with h5py.File(G / "geo_temporalCoherence.h5", "r") as h:
        c = h["temporalCoherence"][ys, xs]
    with h5py.File(G / "geo_bridged.h5", "r") as h:
        reg = h["region"][ys, xs]
    yy = y0 + dy * np.arange(ys.start, ys.stop)
    xx = x0 + dx * np.arange(xs.start, xs.stop)
    d = np.hypot((yy[:, None] - la) * k, (xx[None, :] - lo) * k * np.cos(np.radians(la)))
    ok = np.isfinite(v) & (v != 0) & np.isfinite(c) & (c >= FLOOR)
    disc, ring = ok & (d <= R_IN), ok & (d >= R0) & (d <= R1)
    md = float(np.median(v[disc])) if disc.any() else None
    mr = float(np.median(v[ring])) if ring.any() else None
    diff = None if md is None or mr is None else md - mr
    rg = reg[d <= R_IN]
    rg = rg[np.isfinite(rg)].astype(int)
    regs = {str(int(r)): int((rg == r).sum()) for r in np.unique(rg)}
    st_steps = []
    for line in steps_txt:
        f = line.split()
        if f and f[0] == s:
            try:
                dt = ngl_date(f[1])
            except ValueError:
                continue
            st_steps.append({"date": dt, "type": int(f[2]), "what": " ".join(f[3:]),
                             "in_radar_window": win0 <= dt <= win1})
    rows[s] = {
        "piece": pieces.get(s), "lat": la, "lon": lo,
        "disc_100m_median_mm_yr": md, "disc_cells": int(disc.sum()),
        "disc_cells_all": int((d <= R_IN).sum()),
        "ring_300_1000m_median_mm_yr": mr, "ring_cells": int(ring.sum()),
        "disc_minus_ring_mm_yr": diff,
        "verdict": None if diff is None else ("local" if abs(diff) > LIMIT else "not local"),
        "bridged_regions_in_disc": regs,
        "bridged": any(int(r) > 0 or int(r) == -2 for r in regs),
        "harness_radar_rate_mm_yr": rates.get(s, {}).get("insar"),
        "harness_gnss_rate_mm_yr": rates.get(s, {}).get("gnss"),
        "gnss_steps_ngl": st_steps,
    }

warn = [w for w in V.get("warnings", []) if any(s in str(w) for s in stations)]
step_check = V.get("truth", {}).get("step_check", {})
out = {
    "what": "G2 (CYCLE2_PLAN.md): radar disc (<=100 m) against the 300-1000 m ring, reliable cells (temporal "
            "coherence >= 0.4), LOS mm/yr from geo_velocity.h5; report only",
    "rule": "local if |disc - ring| > 3 mm/yr, else not local (fixed before reading)",
    "source": str(K), "radar_window": [win0, win1],
    "stations": rows,
    "harness_step_warnings": warn,
    "harness_step_check": step_check,
    "type_codes": "NGL steps.txt: type 1 = equipment change, type 2 = earthquake (distance km, magnitude, event id)",
    "site_log": "no NGL/SOPAC site log on THE-COW offline; only NGL steps.txt (validation gnss_cache/ngl_steps.txt)",
}
OUT.parent.mkdir(parents=True, exist_ok=True)
OUT.write_text(json.dumps(out, indent=1))
print(f"{'stn':5} pc {'disc':>7} {'n':>5} {'ring':>7} {'n':>6} {'diff':>7}  verdict    bridged  harness r/g")
for s, r in rows.items():
    f = lambda v: f"{v:7.2f}" if v is not None else "   none"   # noqa: E731
    print(f"{s:5} {r['piece']:>2} {f(r['disc_100m_median_mm_yr'])} {r['disc_cells']:5d} {f(r['ring_300_1000m_median_mm_yr'])} "
          f"{r['ring_cells']:6d} {f(r['disc_minus_ring_mm_yr'])}  {str(r['verdict']):10} {str(r['bridged']):6} "
          f"{r['harness_radar_rate_mm_yr']}/{r['harness_gnss_rate_mm_yr']}")

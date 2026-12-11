"""Protocol 38 (storm surge, 10 Dec 2026): what is left after the reanalysis lift (fix S3). Data only, DEV (Sandy).
The edge level is the nearest complete gauge's observed peak plus NOAA CORA's difference between site and gauge
(FloodSim benchmarks/surge/cora_check.py). The compressor reads measured minus that level at the Sandy marks, with the
null drawn by shuffling whole gauges (Protocol 37 showed the row shuffle flatters gauge-level terms).
   python physics/flood_surge_p38.py <FloodSim>/benchmarks/surge
"""
from __future__ import annotations
import argparse, json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from physlib import guards as Q, engine as E  # noqa: E402
from physlib.surge_terms import FLOOD_SURGE  # noqa: E402
from physics.flood_triage_p28 import state_folds, summarise  # noqa: E402
from physics.flood_surge_p33 import km, LANDFALL, SOUND_HEAD, SOUND_MOUTH  # noqa: E402


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("surge"); ap.add_argument("--out", default="results/physics/flood_surge_p38.json")
    ap.add_argument("--B", type=int, default=200); ap.add_argument("--N", type=int, default=99)
    a = ap.parse_args(); d = Path(a.surge)
    base = {m["id"]: m for m in json.loads((d / "data/baseline.json").read_text())["marks"]}
    G = {k: g for k, g in json.loads((d / "data/sandy-coops-peaks.json").read_text()).items() if g.get("navd") and g.get("complete")}
    rows = []
    for r in json.loads((d / "results/cora-check.json").read_text())["marks"]:
        m = base[r["id"]]; near = sorted((km(m["lat"], m["lon"], g["lat"], g["lon"]), k) for k, g in G.items())
        (d1, k1), (d2, k2) = near[0], near[1]
        south_shore = m["state"] in ("NJ",) or (m["state"] == "NY" and m["lat"] < 40.72 and m["lon"] > -73.95)
        rows.append({"state": m["state"], "gauge": r["gauge"], "y": -r["s3"], "y0": -r["base"], "eta1": G[k1]["peak"], "eta2": G[k2]["peak"], "d1": d1, "d2": d2,
                     "open": float(m["water"] == "open ocean"), "debris": float(m["type"] == "Debris"), "indoors": float(m["indoors"]),
                     "river": float(m["water"] == "tidal river or creek"), "sound": float(m["water"] == "sound"),
                     "head_frac": min(1.0, max(0.0, (SOUND_MOUTH - m["lon"]) / (SOUND_MOUTH - SOUND_HEAD))),
                     "backbay": float(m["water"] == "bay or harbor" and south_shore), "right_of_track": float(m["lat"] > LANDFALL[0]),
                     "d_landfall": km(m["lat"], m["lon"], *LANDFALL), "clipped": 0.0, "poor": float(m["quality"].startswith(("Fair", "Poor", "Unknown"))),
                     "cora_km": r["cora_km"], "dead_zone": float(not m["gauge_ok"]), "lift": r["lift"]})
    y = np.array([r["y"] for r in rows]); ctx = {k: np.array([r[k] for r in rows], float) for k in rows[0] if k not in ("state", "gauge", "y", "y0")}
    terms = [t for t in FLOOD_SURGE if t.name != "gauge_clipped"]; fl = state_folds(rows, k=5)
    gid = {g: i for i, g in enumerate(sorted({r["gauge"] for r in rows}))}; clusters = np.array([gid[r["gauge"]] for r in rows])
    res = Q.analyse(terms, ctx, y, E.Grid(0.01, -10.0, 10.0), folds=fl, bootstrap_B=a.B, null_N=a.N, grammar=False, null_clusters=clusters, name="P38 surge after reanalysis lift")
    out = {"protocol": "38 (storm surge: residual after the CORA lift; DEV; null clustered by gauge)", "gauges": len(gid),
           **summarise(res, y, {"terms_offered": [t.name for t in terms]})}
    alone = {}
    for b in res["_built"]:
        if b.cols is None: continue
        Xb = np.column_stack([np.ones(len(y)), b.cols]); c = np.linalg.lstsq(Xb, y, rcond=None)[0]
        alone[b.name] = {"coef": [float(v) for v in c[1:]], "median_abs_after": float(np.median(np.abs(y - Xb @ c)))}
    out["alone"] = alone; out["fitted_median_abs"] = float(np.median(np.abs(y - res["_mu"])))
    dz = ctx["dead_zone"] > 0
    out["dead_zone"] = {"n": int(dz.sum()), "median_resid": float(np.median(y[dz])), "median_abs": float(np.median(np.abs(y[dz]))), "elsewhere_median_abs": float(np.median(np.abs(y[~dz])))}
    print(json.dumps({k: out[k] for k in ("n", "winner", "coef", "null_p", "transfers", "verdict", "median_abs", "fitted_median_abs", "dead_zone")}, indent=1, default=float))
    print("alone", json.dumps({k: (round(v["coef"][0], 3), round(v["median_abs_after"], 3)) for k, v in alone.items()}))
    Path(a.out).write_text(json.dumps(out, indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o)))


if __name__ == "__main__":
    main()

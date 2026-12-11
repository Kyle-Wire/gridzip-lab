"""Protocol 33 (storm surge, 10 Dec 2026): what in the miss between the tide gauge's peak and the Sandy 2012 high-water
marks the compressor can name. No model run is read: the "model" is the gauge peak FloodSim holds on its tidal edge.
Sandy is the surge fast loop's DEV event (FloodSim benchmarks/surge/FASTLOOP.md): leads, not results.
   python physics/flood_surge_p33.py <FloodSim>/benchmarks/surge/data/baseline.json [--app]
--app scores the gauge the app picks today (nearest, whatever its record), so the clipped-gauge term is live.
"""
from __future__ import annotations
import argparse, json, math, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from physlib import guards as Q, engine as E  # noqa: E402
from physlib.surge_terms import FLOOD_SURGE  # noqa: E402
from physics.flood_triage_p28 import state_folds, summarise, lead_table  # noqa: E402

LANDFALL = (39.4, -74.4)       # NHC: near Brigantine, NJ, 23:30 UTC 29 Oct 2012
SOUND_HEAD, SOUND_MOUTH = -73.78, -72.0   # Long Island Sound: Throgs Neck to The Race (longitude)


def km(a, b, c, d):
    p = math.pi / 180; return 6371 * math.hypot((d - b) * p * math.cos((a + c) * p / 2), (c - a) * p)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("baseline"); ap.add_argument("--out", default="results/physics/flood_surge_p33.json")
    ap.add_argument("--peaks", default=None); ap.add_argument("--app", action="store_true")
    ap.add_argument("--B", type=int, default=200); ap.add_argument("--N", type=int, default=49); ap.add_argument("--max-km", type=float, default=60)
    a = ap.parse_args(); base = json.loads(Path(a.baseline).read_text())
    G = {k: g for k, g in json.loads(Path(a.peaks or Path(a.baseline).with_name("sandy-coops-peaks.json")).read_text()).items() if g.get("navd") and g.get("complete")}
    M = [m for m in base["marks"] if m["gauge2_km"] <= a.max_km]
    rows = []
    for m in M:
        near = sorted((km(m["lat"], m["lon"], g["lat"], g["lon"]), k) for k, g in G.items())
        (d1, k1), (d2, k2) = near[0], near[1]
        south_shore = m["state"] in ("NJ",) or (m["state"] == "NY" and m["lat"] < 40.72 and m["lon"] > -73.95)
        rows.append({"state": m["state"], "y": -(m["err_app"] if a.app else m["err"]),      # measured - model
                     "eta1": G[k1]["peak"], "eta2": G[k2]["peak"], "d1": d1, "d2": d2, "open": float(m["water"] == "open ocean"),
                     "debris": float(m["type"] == "Debris"), "indoors": float(m["indoors"]), "river": float(m["water"] == "tidal river or creek"),
                     "sound": float(m["water"] == "sound"), "head_frac": min(1.0, max(0.0, (SOUND_MOUTH - m["lon"]) / (SOUND_MOUTH - SOUND_HEAD))),
                     "backbay": float(m["water"] == "bay or harbor" and south_shore),
                     "right_of_track": float(m["lat"] > LANDFALL[0]), "d_landfall": km(m["lat"], m["lon"], *LANDFALL),
                     "clipped": float(a.app and not m["gauge_ok"]), "poor": float(m["quality"].startswith(("Fair", "Poor", "Unknown")))})
    y = np.array([r["y"] for r in rows]); ctx = {k: np.array([r[k] for r in rows], float) for k in rows[0] if k not in ("state", "y")}
    terms = [t for t in FLOOD_SURGE if a.app or t.name != "gauge_clipped"]
    fl = state_folds(rows, k=5)
    res = Q.analyse(terms, ctx, y, E.Grid(0.01, -10.0, 10.0), folds=fl, bootstrap_B=a.B, null_N=a.N, grammar=False, name="P33 surge baseline" + (" (app gauge)" if a.app else ""))
    out = {"protocol": "33 (storm surge: gauge peak vs Sandy marks; DEV only; leads only)", "app_gauge": a.app,
           **summarise(res, y, {"leads": lead_table(res, fl), "terms_offered": [t.name for t in terms]})}
    X = np.column_stack([np.ones(len(y))] + [b.cols for b in res["_built"] if b.name in res["winner"]["terms"]])
    out["fitted_median_abs"] = float(np.median(np.abs(y - res["_mu"])))
    # each term alone: the drop in median |miss| from a one-term least-squares fit (a reading aid, not a verdict)
    alone = {}
    for b in res["_built"]:
        if b.cols is None: continue
        Xb = np.column_stack([np.ones(len(y)), b.cols]); c = np.linalg.lstsq(Xb, y, rcond=None)[0]
        alone[b.name] = {"coef": [float(v) for v in c[1:]], "median_abs_after": float(np.median(np.abs(y - Xb @ c)))}
    out["alone"] = alone
    print("winner", res["winner"]["terms"], [round(c, 3) if isinstance(c, float) else c for c in res["winner"]["coef"]],
          "sd", round(res["sd_before"], 3), "->", round(res["sd_after"], 3), "bits/reading", round(res["bits_saved_per_reading"], 3), "null p", out["null_p"])
    print("median |miss|", round(out["median_abs"], 3), "->", round(out["fitted_median_abs"], 3)); print("leads", json.dumps(out["leads"])); print("alone", json.dumps(alone))
    Path(a.out).parent.mkdir(parents=True, exist_ok=True); Path(a.out).write_text(json.dumps(out, indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o)))
    print("wrote", a.out)


if __name__ == "__main__":
    main()

"""Protocol 24 (physics/PROTOCOL-24.md): what carries FloodSim 2D's misses at the RT-2 gauges. Written before the
RT-2 verdict was read.

Usage: python physics/flood_rt2_p24.py <FloodSim checkout> [--out results/physics/flood_rt2_p24.json]
Reads benchmarks/rating/rt2/verdict.json (site errors), rt2/results/<id>.rt1.json (each reach's build record) and
rt2/sites.json (bridges from the structure check).
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from physlib import guards as Q, terms as T  # noqa: E402
from physlib import engine as E  # noqa: E402

GRID = E.Grid(0.02, -10.0, 10.0)
CFS = 0.028316846592


def rows_for(fs: Path):
    rt2 = fs / "benchmarks/rating/rt2"
    v = json.loads((rt2 / "verdict.json").read_text())
    sites = {s["id"]: s for s in json.loads((rt2 / "sites.json").read_text())["sites"]}
    rows = []
    for s in v["sites"]:
        if not s.get("scored"):
            continue
        b = json.loads((rt2 / "results" / f"{s['id']}.rt1.json").read_text())
        found = sites.get(s["id"], {}).get("found", [])
        rows.append({"id": s["id"], "state": s.get("state") or "?", "err": float(s["error"]),
                     "S": float(b["slope"]), "d_bf": float(b["bankfull"]["D"]),
                     "hidden_m": float(b["lidarNearGauge"]) - float(b["ghRange"][0]),
                     "q_top": float(max(q for q, _ in b["steps"])), "q2": float(b["q2Cfs"]) * CFS,
                     "bridge": float(any(f.get("kind") == "bridge" and abs(f.get("s", 1e9)) <= 100 for f in found))})
    return rows


def state_folds(rows, k=5, seed=24):
    states = sorted({r["state"] for r in rows}); rng = np.random.default_rng(seed); rng.shuffle(states)
    groups = [set(states[i::k]) for i in range(k)]; idx = np.arange(len(rows)); st = np.array([r["state"] for r in rows])
    return [(f"leave out states {sorted(g)}", idx[~np.isin(st, list(g))], idx[np.isin(st, list(g))]) for g in groups if np.isin(st, list(g)).any()]


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("floodsim"); ap.add_argument("--out", default="results/physics/flood_rt2_p24.json")
    ap.add_argument("--B", type=int, default=200); ap.add_argument("--N", type=int, default=19)
    a = ap.parse_args(); rows = rows_for(Path(a.floodsim))
    keys = ["S", "d_bf", "hidden_m", "q_top", "q2", "bridge"]
    y = np.array([r["err"] for r in rows]); ctx = {k: np.array([r[k] for r in rows], float) for k in keys}
    res = Q.analyse(T.FLOOD_RT2, ctx, y, GRID, folds=state_folds(rows), bootstrap_B=a.B, null_N=a.N,
                    groups=np.array([r["id"] for r in rows]), name="P24 FloodSim 2D at RT-2 gauges")
    gd = res["guards"]
    out = {"protocol": "24 (lead only)", "n": res["n"], "winner": res["winner"]["terms"], "coef": res["winner"]["coef"],
           "bits_saved_per_reading": res["bits_saved_per_reading"], "sd_before": res["sd_before"], "sd_after": res["sd_after"],
           "transfers": res["transfers"], "verdict": Q.verdict(res), "null_p": gd.get("null_bits_saved", {}).get("p"),
           "inclusion": gd.get("inclusion"), "folds": res.get("folds"), "median_abs": float(np.median(np.abs(y))),
           "mean": float(np.mean(y)), "rows": rows}
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    Path(a.out).write_text(json.dumps(out, indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o)))
    print("n", out["n"], "median|r|", round(out["median_abs"], 3), "mean", round(out["mean"], 3))
    print("winner", out["winner"], out["coef"], "sd", out["sd_before"], "->", out["sd_after"])
    print("verdict", out["verdict"], "null p", out["null_p"], "transfers", out["transfers"]); print("inclusion", out["inclusion"])


if __name__ == "__main__":
    main()

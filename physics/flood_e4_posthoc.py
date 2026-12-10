"""Protocol 22 (post hoc, spent data, a lead only): which reach terms carry rule M's E4 misses?

Usage: python physics/flood_e4_posthoc.py <CHI checkout> [--out results/physics/flood_e4_posthoc.json]
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from physlib import engine as E, guards as Q, terms as T  # noqa: E402

GRID = E.Grid(0.01, -5.0, 5.0)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("chi"); ap.add_argument("--out", default="results/physics/flood_e4_posthoc.json")
    ap.add_argument("--B", type=int, default=200); ap.add_argument("--N", type=int, default=19)
    a = ap.parse_args()
    d = json.loads((Path(a.chi) / "docs/validation/walls-4/e4-pairs.json").read_text())
    draw = {(p["upper"]["site"], p["lower"]["site"]): p for p in json.loads((Path(a.chi) / "docs/validation/walls-4/pairs-draw.json").read_text())["draw"]}
    rows, gross = [], []
    for r in d["pairs"]:
        if r.get("error"): continue
        M = r["M"]; n_sec = max(1.0, M["reach_km"] * 1000 / 200); p = draw[(r["upper"], r["lower"])]
        S = r["fallback"]["S"]; Lb = 0.7 * r["bankfull_upper"]["D"] / S if S and S > 0 else float("nan")
        row = {"upper": r["upper"], "state": r["state"], "err": M["error"], "frac_wide": float(M["half_m"] >= 4800),
               "glass_share": M["glass"] / n_sec, "crit_share": M["critical"] / n_sec, "reach_over_Lb": M["reach_km"] * 1000 / Lb,
               "ln_q": math.log(max(r["q_m3s"], 0.1)), "lon": p["upper"]["lon"]}
        (gross if abs(row["err"]) > 5 else rows).append(row)
    y = np.array([r["err"] for r in rows]); ctx = {k: np.array([r[k] for r in rows]) for k in ("frac_wide", "glass_share", "crit_share", "reach_over_Lb", "ln_q")}
    west = np.array([r["lon"] < -95 for r in rows]); folds = [("train east, test west", np.where(~west)[0], np.where(west)[0]), ("train west, test east", np.where(west)[0], np.where(~west)[0])]
    terms = [t for t in T.FLOOD_REACH if all(k in ctx for k in t.needs)]
    res = Q.analyse(terms, ctx, y, GRID, folds=folds, bootstrap_B=a.B, null_N=a.N, name="E4 rule M reach terms")
    gd = res["guards"]
    out = {"protocol": "22 (post hoc; spent data; lead only)", "n": res["n"], "gross_faults": gross, "terms_offered": [t.name for t in terms],
           "winner": res["winner"]["terms"], "coef": res["winner"]["coef"], "bits_saved_per_reading": res["bits_saved_per_reading"],
           "sd_before": res["sd_before"], "sd_after": res["sd_after"], "transfers": res["transfers"], "verdict": Q.verdict(res),
           "null_p": gd.get("null_bits_saved", {}).get("p"), "inclusion": gd.get("inclusion"), "rows": rows}
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    Path(a.out).write_text(json.dumps(out, indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o)))
    print("n", out["n"], "gross", [(g["upper"], round(g["err"], 2)) for g in gross])
    print("winner", out["winner"], out["coef"], "bits/reading", out["bits_saved_per_reading"], "sd", out["sd_before"], "->", out["sd_after"])
    print("verdict", out["verdict"], "null p", out["null_p"], "transfers", out["transfers"]); print("inclusion", out["inclusion"])


if __name__ == "__main__":
    main()

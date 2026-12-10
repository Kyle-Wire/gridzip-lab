"""Protocol 23 (post hoc, spent data, a lead only): what carries the ~1 m low miss of the connected step with plain
0.06 banks on E4 and E6, now that the E5/E6 tool faults are fixed?

Usage: python physics/flood_gap_p23.py <CHI checkout> [--datum docs/validation/walls-4/gauge-datum-quality.json]
       [--out results/physics/flood_gap_p23.json]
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
from physlib import guards as Q, terms as T  # noqa: E402
from physlib import engine as E  # noqa: E402

GRID = E.Grid(0.02, -30.0, 30.0)
FT = 0.3048


def rows_for(chi: Path, run: str, draws: list[str], datum: dict | None):
    d = json.loads((chi / f"docs/validation/walls-4/{run}-pairs.json").read_text())
    draw = {}
    for f in draws:
        for p in json.loads((chi / f"docs/validation/walls-4/{f}").read_text())["draw"]:
            draw[(p["upper"]["site"], p["lower"]["site"])] = p
    out, gross = [], []
    for r in d["pairs"]:
        b = r.get("M_banks006") or {}
        if r.get("error") or "error" not in b or "start_m" not in (r.get("M") or {}):
            continue
        p = draw[(r["upper"], r["lower"])]
        S = (r["truth_m"] - r["M"]["start_m"]) / (r["M"]["reach_km"] * 1000)   # gauged head over reach length
        L = r["M"]["reach_km"] * 1000
        row = {"run": run, "upper": r["upper"], "lower": r["lower"], "state": r["state"], "err": b["error"],
               "S": max(S, 1e-5), "end_gap_m": L - math.floor(L / 200) * 200, "d_bf": r["bankfull_upper"]["D"],
               "ngvd29": float(p["upper"]["datum"] == "NGVD29"), "lon": p["upper"]["lon"]}
        if datum is not None:
            q = datum.get(r["upper"], {})
            row["map_datum"] = float((q.get("alt_meth_cd") or "").strip().upper() == "M")
            try:
                row["datum_acy_m"] = float(q.get("alt_acy_va")) * FT
            except (TypeError, ValueError):
                row["datum_acy_m"] = float("nan")
        (gross if abs(row["err"]) > 30 else out).append(row)
    return out, gross


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("chi"); ap.add_argument("--datum"); ap.add_argument("--out", default="results/physics/flood_gap_p23.json")
    ap.add_argument("--B", type=int, default=200); ap.add_argument("--N", type=int, default=19)
    ap.add_argument("--navd88-only", action="store_true", help="A1: leave out NGVD29 upper gauges")
    a = ap.parse_args(); chi = Path(a.chi)
    datum = json.loads((chi / a.datum).read_text()) if a.datum else None
    if datum is not None and "sites" in datum:
        datum = datum["sites"]
    r4, g4 = rows_for(chi, "e4", ["pairs-draw.json"], datum)
    r6, g6 = rows_for(chi, "e6", ["pairs-draw-e6.json"], datum)
    rows = r4 + r6
    if a.navd88_only:
        rows = [r for r in rows if not r["ngvd29"]]
    if datum is not None:
        rows = [r for r in rows if not math.isnan(r["datum_acy_m"])]
    keys = ["S", "end_gap_m", "d_bf"] + ([] if a.navd88_only else ["ngvd29"]) + (["map_datum", "datum_acy_m"] if datum is not None else [])
    y = np.array([r["err"] for r in rows]); ctx = {k: np.array([r[k] for r in rows], float) for k in keys}
    e4 = np.array([r["run"] == "e4" for r in rows])
    folds = [("train E4, test E6", np.where(e4)[0], np.where(~e4)[0]), ("train E6, test E4", np.where(~e4)[0], np.where(e4)[0])]
    terms = [t for t in T.FLOOD_REACH2 if all(k in ctx for k in t.needs)]
    res = Q.analyse(terms, ctx, y, GRID, folds=folds, bootstrap_B=a.B, null_N=a.N, groups=np.array([r["upper"] for r in rows]),
                    name="P23 connected step, 0.06 banks")
    gd = res["guards"]
    out = {"protocol": "23 (post hoc; spent data; lead only)", "n": res["n"], "with_datum": datum is not None,
           "gross_faults": g4 + g6, "terms_offered": [t.name for t in terms], "winner": res["winner"]["terms"],
           "coef": res["winner"]["coef"], "bits_saved_per_reading": res["bits_saved_per_reading"],
           "sd_before": res["sd_before"], "sd_after": res["sd_after"], "transfers": res["transfers"],
           "verdict": Q.verdict(res), "null_p": gd.get("null_bits_saved", {}).get("p"), "inclusion": gd.get("inclusion"),
           "median_abs_before": float(np.median(np.abs(y))), "bias_before": float(np.median(y)), "rows": rows}
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    Path(a.out).write_text(json.dumps(out, indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o)))
    print("n", out["n"], "gross", [(g["run"], g["upper"], round(g["err"], 2)) for g in out["gross_faults"]])
    print("median|r|", round(out["median_abs_before"], 2), "bias", round(out["bias_before"], 2))
    print("winner", out["winner"], out["coef"], "bits/reading", out["bits_saved_per_reading"], "sd", out["sd_before"], "->", out["sd_after"])
    print("verdict", out["verdict"], "null p", out["null_p"], "transfers", out["transfers"]); print("inclusion", out["inclusion"])


if __name__ == "__main__":
    main()

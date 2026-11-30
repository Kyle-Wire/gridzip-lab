"""Protocol 18 (post hoc, spent data, a lead only): do FloodSim's wall-check misses follow the river edge?

Reads committed Climate Home Inspection files only (no model run):
  docs/validation/walls-test/*.json         round 1 test towns, rule D errors per mark (one scored run each)
  docs/validation/walls-tuning/lumber-*.json Lumber tuning runs, incl. the same box at edge 16.62 m and 16.26 m
  docs/validation/walls-2/*.json            round 2 rule E reaches and their gauge checks (E0)
  docs/validation/flood-walls-marks.csv     mark positions
Usage: python physics/flood_edge.py <CHI checkout> --out results/physics/flood_edge.json

Parts
  A  Lumber edge pair: the change in each mark's error between edge 16.62 and 16.26 m against edge_backwater
     (Δη·exp(−x/λLb), coefficient fixed at 1). A held level that reaches the marks whole gives slope 1 and λ large.
  B  Pooled marks (round 1 test towns + Lumber A19): FLOOD_EDGE edge_reach with x = straight distance from the mark to
     the box's river exit, Lb = 0.7·D/S from round 2's reach at that town, against town offsets and mark kind.
  C  Round 2 gauges: how much of each miss a single decaying start error explains, and the start error that implies.
Distances are straight lines (no river path offline); fine inside one box, noted where it matters.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from physlib import engine as E, guards as Q, terms as T  # noqa: E402

GRID = E.Grid(0.01, -5.0, 5.0)


def dist_m(a, b):
    """Equirectangular distance between (lon, lat) points, metres."""
    lat = math.radians((a[1] + b[1]) / 2)
    return math.hypot((a[0] - b[0]) * math.cos(lat), a[1] - b[1]) * 111_320.0


def marks(chi):
    out = {}
    with open(chi / "docs/validation/flood-walls-marks.csv", newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            out[(r["site"], r["hwm_id"])] = r
    return out


def errs(path):
    d = json.loads(Path(path).read_text())
    return d["site"], {m["hwm_id"]: m for m in d["depth"] if "err_m" in m}


# exit point and Lb per town: from round 2 rule E (walls-2) where it ran; test-input exits otherwise
def towns(chi):
    v = chi / "docs/validation"
    ti = json.loads((v / "walls-test-inputs.json").read_text())
    lum = json.loads((v / "walls-2/edge-lumber-sc-2016.json").read_text())
    e0 = {g["site"]: g for g in json.loads((v / "walls-2/e0-gauges.json").read_text())["gauges"]}
    lb = lambda g: 0.7 * g["start"]["depth"] / g["S"]  # noqa: E731  Samuels with the reach's own normal depth
    return {
        "lumber-sc-2016": {"exit": lum["exit"], "Lb": 0.7 * lum["start"]["depth"] / lum["S"]},
        "little-sioux-ia-2019": {"exit": ti["little-sioux-ia-2019"]["exit"], "Lb": lb(e0["06605850"])},
        "meramec-mo-2015": {"exit": ti["meramec-mo-2015"]["exit"], "Lb": lb(e0["07019000"])},
        # San Lorenzo's reach is tidal-flat (S 1e-5, normal depth meaningless): Lb from its box only, flagged
        "san-lorenzo-ca-2023": {"exit": ti["san-lorenzo-ca-2023"]["exit"], "Lb": None},
    }


def part_a(chi, M, TW):
    v = chi / "docs/validation/walls-tuning"
    _, hi = errs(v / "lumber-sc-2016-edge-thinfilm-A13.json")      # edge 16.62 m
    _, lo = errs(v / "lumber-sc-2016-edge2-thinfilm-A13.json")     # edge 16.26 m
    deta = 16.62 - 16.26
    rows = []
    for k in sorted(set(hi) & set(lo)):
        m = M[("lumber-sc-2016", k)]
        x = dist_m((float(m["lon"]), float(m["lat"])), TW["lumber-sc-2016"]["exit"])
        rows.append({"hwm_id": k, "x_m": round(x), "d_err_m": round(hi[k]["err_m"] - lo[k]["err_m"], 3), "kind": hi[k]["kind"]})
    x = np.array([r["x_m"] for r in rows], float); d = np.array([r["d_err_m"] for r in rows])
    Lb = TW["lumber-sc-2016"]["Lb"]
    pred = deta * np.exp(-x / Lb)
    share = d / deta
    return {"delta_edge_m": deta, "Lb_m": round(Lb), "n_wet_both": len(rows), "rows": rows,
            "mean_share_of_edge_change": round(float(share.mean()), 3), "share_sd": round(float(share.std(ddof=1)), 3) if len(rows) > 1 else None,
            "pred_mean_share": round(float((pred / deta).mean()), 3),
            "rmse_vs_edge_backwater_m": round(float(np.sqrt(np.mean((d - pred) ** 2))), 3),
            "corr_share_x": round(float(np.corrcoef(x, share)[0, 1]), 3) if len(rows) > 2 else None,
            "dry_in_one": sorted(set(hi) ^ set(lo))}


def part_b(chi, M, TW, B=30, N=19):
    v = chi / "docs/validation"
    files = [v / "walls-test" / f"{t}.json" for t in ("little-sioux-ia-2019", "meramec-mo-2015", "san-lorenzo-ca-2023")]
    files.append(v / "walls-tuning/lumber-sc-2016-closed-A19.json")
    rows = []
    for p in files:
        site, e = errs(p)
        tw = TW[site]
        for k, m in e.items():
            mk = M[(site, k)]
            x = dist_m((float(mk["lon"]), float(mk["lat"])), tw["exit"])
            rows.append({"site": site, "hwm_id": k, "err": m["err_m"], "x": x, "Lb": tw["Lb"], "kind_hag": float(m["kind"] == "depth"),
                         "at_building": float(mk["at_building"] == "1")})
    # San Lorenzo has no usable Lb: use the pooled median Lb so its marks enter on distance alone (stated)
    lbs = [r["Lb"] for r in rows if r["Lb"]]
    for r in rows:
        if r["Lb"] is None: r["Lb"] = float(np.median(lbs)); r["Lb_note"] = "pooled median"
    y = np.array([r["err"] for r in rows]); s = np.array([r["site"] for r in rows])
    ctx = {"x_up": np.array([r["x"] for r in rows]), "Lb": np.array([r["Lb"] for r in rows]),
           "kind_hag": np.array([r["kind_hag"] for r in rows]), "at_building": np.array([r["at_building"] for r in rows]),
           "site_onehot": T._onehot(s)}
    terms = [t for t in list(T.FLOOD_EDGE) + list(T.FLOOD_WALL) if all(k in ctx for k in t.needs)]
    folds = [(f"leave out {k}", np.where(s != k)[0], np.where(s == k)[0]) for k in sorted(set(s.tolist()))]
    res = Q.analyse(terms, ctx, y, GRID, folds=folds, groups=s, bootstrap_B=B, null_N=N, name="flood edge pooled")
    gd = res["guards"]
    by_site = {k: {"n": int((s == k).sum()), "median_err_m": round(float(np.median(y[s == k])), 3),
                   "x_km_range": [round(float(ctx["x_up"][s == k].min()) / 1e3, 2), round(float(ctx["x_up"][s == k].max()) / 1e3, 2)],
                   "x_over_Lb_median": round(float(np.median(ctx["x_up"][s == k] / ctx["Lb"][s == k])), 3)} for k in sorted(set(s.tolist()))}
    return {"n": res["n"], "terms_offered": [t.name for t in terms], "winner": res["winner"]["terms"], "coef": res["winner"]["coef"],
            "bits_saved_per_reading": res["bits_saved_per_reading"], "sd_before": res["sd_before"], "sd_after": res["sd_after"],
            "holdout": res["holdout"], "transfers": res["transfers"], "verdict": Q.verdict(res),
            "null_p": gd.get("null_bits_saved", {}).get("p"), "inclusion": gd.get("inclusion"),
            "group_confound": gd.get("group_confound"), "by_site": by_site, "rows": rows}


def part_c(chi):
    v = chi / "docs/validation/walls-2/e0-gauges.json"
    g = json.loads(v.read_text())
    out = []
    items = [(x["name"], x) for x in g["gauges"]] + [("Lumber box exit (A11 16.62 m)", dict(g["lumber_box_exit_not_gating"], diff_m=g["lumber_box_exit_not_gating"]["diff_m"]))]
    for name, x in items:
        Lb = 0.7 * x["start"]["depth"] / x["S"]; L = x.get("reach_km", x.get("L", 0) / 1e3 if x.get("L") else None)
        L = x["reach_km"] if "reach_km" in x else None
        f = math.exp(-L * 1e3 / Lb) if L else None
        out.append({"name": name, "miss_m": x["diff_m"], "reach_km": L, "Lb_km": round(Lb / 1e3, 1), "reach_over_Lb": round(L * 1e3 / Lb, 2) if L else None,
                    "start_depth_m": round(x["start"]["depth"], 2), "glass_sections": x.get("overtopped", x.get("overtopped")),
                    "implied_start_error_m": round(x["diff_m"] / f, 2) if f else None})
    return out


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("chi"); ap.add_argument("--out", default="results/physics/flood_edge.json")
    a = ap.parse_args(); chi = Path(a.chi)
    M = marks(chi); TW = towns(chi)
    res = {"protocol": "18 (post hoc; spent data; lead only)", "A_lumber_edge_pair": part_a(chi, M, TW),
           "B_pooled": part_b(chi, M, TW), "C_round2_gauges": part_c(chi)}
    Path(a.out).write_text(json.dumps(res, indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o)))
    A, B = res["A_lumber_edge_pair"], res["B_pooled"]
    print("A", {k: A[k] for k in A if k != "rows"})
    for r in A["rows"]: print("  ", r)
    print("B winner", B["winner"], B["coef"], "bits", B["bits_saved_per_reading"], "sd", B["sd_before"], "->", B["sd_after"], "verdict", B["verdict"], "null p", B["null_p"])
    print("  inclusion", B["inclusion"]); print("  by site", B["by_site"])
    for r in res["C_round2_gauges"]: print("C", r)


if __name__ == "__main__":
    main()

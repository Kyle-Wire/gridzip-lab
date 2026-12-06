"""Protocol 26 (physics/PROTOCOL-26.md): flood cycle 1 triage on DEV misses only (post hoc, spent data, leads only).

Usage: python physics/flood_triage_p26.py <CHI checkout> <FloodSim checkout> [--out results/physics/flood_triage_p26.json]

Part A: CHI round 4 gauge pairs E7-E9 (1D connected step, rule M'), r = measured - model at the upper gauge.
Part B: FloodSim BED-1 (91 non-RT gauges), y = ln(measured / Bieger) for depth and width.
Every gauge on FloodSim's RT-2 or RT-3 roster (the TEST set) is dropped before anything else is read.
"""
from __future__ import annotations

import argparse
import json
import math
import subprocess
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from physlib import guards as Q, terms as T, audit_terms as AT  # noqa: E402
from physlib import engine as E  # noqa: E402

FT = 0.3048
BAD_METH = {"M", "N", "R"}
# Bieger et al. 2015 physiographic divisions, by state (crude: a state can span two divisions; we take the larger share)
DIVISION = {
    **{s: "AHI" for s in ["PA", "WV", "VT", "NH", "ME", "MA", "CT", "RI", "NY", "TN", "Pennsylvania", "West Virginia", "Vermont",
                          "New Hampshire", "Maine", "Massachusetts", "Connecticut", "Rhode Island", "New York", "Tennessee",
                          "VA", "Virginia", "NC", "North Carolina", "MD", "Maryland", "GA", "Georgia", "AL", "Alabama", "SC", "South Carolina"]},
    **{s: "APL" for s in ["FL", "Florida", "LA", "Louisiana", "MS", "Mississippi", "DE", "Delaware", "NJ", "New Jersey"]},
    **{s: "IPL" for s in ["IA", "Iowa", "IL", "Illinois", "IN", "Indiana", "OH", "Ohio", "KS", "Kansas", "NE", "Nebraska", "ND",
                          "North Dakota", "SD", "South Dakota", "OK", "Oklahoma", "TX", "Texas", "KY", "Kentucky", "MI", "Michigan"]},
    **{s: "IHI" for s in ["MO", "Missouri", "AR", "Arkansas"]},
    **{s: "LUP" for s in ["MN", "Minnesota", "WI", "Wisconsin"]},
    **{s: "RMS" for s in ["CO", "Colorado", "WY", "Wyoming", "MT", "Montana", "ID", "Idaho"]},
    **{s: "IMP" for s in ["UT", "Utah", "NV", "Nevada", "AZ", "Arizona", "NM", "New Mexico"]},
    **{s: "PMS" for s in ["CA", "California", "OR", "Oregon", "WA", "Washington"]},
}


def test_ids(floodsim: Path) -> set[str]:
    """Every RT-2 / RT-3 roster or reserve id (ids only, from the site lists)."""
    out = set()
    for p in ["benchmarks/rating/rt2/sites.json", "benchmarks/rating/rt3/sites.json"]:
        d = json.loads(subprocess.check_output(["git", "-C", str(floodsim), "show", f"origin/main:{p}"]))

        def walk(o):
            if isinstance(o, dict):
                for k, v in o.items():
                    if k == "id" and isinstance(v, str): out.add(v.replace("USGS-", ""))
                    walk(v)
            elif isinstance(o, list):
                for v in o: walk(v)
        walk(d)
    return out


def manning_q(W, D, S, n=0.035):
    A = W * D; P = W + 2 * D; return A * (A / P) ** (2 / 3) * math.sqrt(S) / n


def rows_pairs(chi: Path, test: set[str]):
    w4 = chi / "docs/validation/walls-4"
    datum = {}
    for f in ["gauge-datum-quality.json", "gauge-datum-quality-e7.json"]:
        d = json.loads((w4 / f).read_text()); datum.update(d.get("sites", d))
    rows, gross, dropped = [], [], 0
    for run in ["e7", "e8", "e9"]:
        for r in json.loads((w4 / f"{run}-pairs.json").read_text())["pairs"]:
            if r["upper"] in test or r["lower"] in test: dropped += 1; continue
            M = r.get("M") or {}
            if r.get("error") or "level" not in M or "start_m" not in M: continue
            err = M["error"]; L = M["reach_km"] * 1000
            S = max((r["truth_m"] - M["start_m"]) / L, 1e-5)
            W, D = r["bankfull_upper"]["W"], r["bankfull_upper"]["D"]
            qbf = manning_q(W, D, S); q = r["q_m3s"]
            depth = min(4 * D, D * (q / max(qbf, 1e-3)) ** 0.3)
            nsec = max(1, L / 200)
            q_ = datum.get(r["upper"], {}); meth = (q_.get("alt_meth_cd") or "").strip().upper()
            try: acy = float(q_.get("alt_acy_va")) * FT
            except (TypeError, ValueError): acy = float("nan")
            row = {"run": run, "upper": r["upper"], "lower": r["lower"], "state": r["state"], "model_minus_measured": err,
                   "r": -err, "S": S, "d_bf": D, "w_bf": W, "depth": depth, "width": W, "n_model": 0.035, "slope": S,
                   "glass_share": M.get("glass", 0) / nsec, "crit_share": M.get("critical", 0) / nsec, "ln_q": math.log(q),
                   "datum_acy_m": acy, "map_datum": float(meth == "M"), "a9_good": bool(acy <= 1 * FT + 1e-9 and meth not in BAD_METH)}
            (gross if abs(err) > 30 else rows).append(row)
    return rows, gross, dropped


def state_folds(rows, k=5, seed=26):
    states = sorted({r["state"] for r in rows}); rng = np.random.default_rng(seed); rng.shuffle(states)
    groups = [set(states[i::k]) for i in range(k)]; idx = np.arange(len(rows)); st = np.array([r["state"] for r in rows])
    return [(f"leave out {sorted(g)}", idx[~np.isin(st, list(g))], idx[np.isin(st, list(g))]) for g in groups if np.isin(st, list(g)).any()]


def summarise(res, y, extra=None):
    gd = res["guards"]
    out = {"n": res["n"], "winner": res["winner"]["terms"], "coef": res["winner"]["coef"],
           "bits_saved_per_reading": res["bits_saved_per_reading"], "sd_before": res["sd_before"], "sd_after": res["sd_after"],
           "transfers": res.get("transfers"), "holdout": res.get("holdout"), "verdict": Q.verdict(res),
           "null_p": gd.get("null_bits_saved", {}).get("p"), "inclusion": gd.get("inclusion"),
           "median_abs": float(np.median(np.abs(y))), "median": float(np.median(y))}
    if extra: out.update(extra)
    return out


def lead_table(res, folds):
    """Per winning term: inclusion, null p, sign agreement over folds (the protocol's lead rule). Fold signs come from an
    ordinary least-squares refit of the winner's plain columns on each fold's training rows."""
    gd = res["guards"]; inc = gd.get("inclusion", {}); p = gd.get("null_bits_saved", {}).get("p", 1.0); out = {}
    by = {b.name: b for b in res["_built"]}; names = res["winner"]["terms"]; y = res["_y"]
    X = np.column_stack([np.ones(len(y))] + [by[t].cols for t in names]) if names else None
    full = np.linalg.lstsq(X, y, rcond=None)[0] if names else None
    for q, t in enumerate(names):
        signs = []
        for _, tr, _te in folds:
            c = np.linalg.lstsq(X[tr], y[tr], rcond=None)[0]; signs.append(bool(np.sign(c[1 + q]) == np.sign(full[1 + q])))
        out[t] = {"inclusion": inc.get(t, 0.0), "null_p": p, "sign_folds": f"{sum(signs)}/{len(signs)}",
                  "lead": bool(inc.get(t, 0) >= 0.8 and p <= 0.05 and sum(signs) >= 4)}
    return out


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("chi"); ap.add_argument("floodsim")
    ap.add_argument("--out", default="results/physics/flood_triage_p26.json")
    ap.add_argument("--B", type=int, default=200); ap.add_argument("--N", type=int, default=19)
    a = ap.parse_args(); chi, fs = Path(a.chi), Path(a.floodsim)
    test = test_ids(fs)
    out = {"protocol": "26 (post hoc; spent DEV data only; leads only)", "test_ids_dropped_from_view": len(test)}

    # ---------------------------------------------------------------- Part A
    rows, gross, dropped = rows_pairs(chi, test)
    out["A_dropped_for_test_overlap"] = dropped; out["A_gross_faults"] = [(g["run"], g["upper"], round(g["model_minus_measured"], 2)) for g in gross]
    termsA = [t for t in T.FLOOD_REACH2 + T.FLOOD_REACH + AT.AUDIT_FLOOD if t.name in
              {"steep_roughness", "jarrett_n", "narrow_wall", "bankfull_depth", "overtopped_share", "critical_share", "small_river"}]
    termsA2 = termsA + [t for t in T.FLOOD_REACH2 if t.name in {"datum_accuracy", "map_datum"}]
    keys = ["S", "d_bf", "depth", "width", "n_model", "slope", "glass_share", "crit_share", "ln_q"]
    for name, sub, terms, kk in [("A_main_a9_good", [r for r in rows if r["a9_good"]], termsA, keys),
                                  ("A_all_with_datum", [r for r in rows if not math.isnan(r["datum_acy_m"])], termsA2, keys + ["datum_acy_m", "map_datum"])]:
        y = np.array([r["r"] for r in sub]); ctx = {k: np.array([r[k] for r in sub], float) for k in kk}
        G = E.Grid(0.02, -15.0, 15.0)
        fl = state_folds(sub)
        res = Q.analyse(terms, ctx, y, G, folds=fl, bootstrap_B=a.B, null_N=a.N,
                        groups=np.array([r["upper"] for r in sub]), name=f"P26 {name}")
        out[name] = summarise(res, y, {"leads": lead_table(res, fl), "terms_offered": [t.name for t in terms]})
        print(name, "n", res["n"], "median|r|", round(float(np.median(np.abs(y))), 2), "winner", res["winner"]["terms"],
              res["winner"]["coef"], "sd", round(res["sd_before"], 3), "->", round(res["sd_after"], 3), "leads", out[name]["leads"])
    out["A_rows"] = rows

    # ---------------------------------------------------------------- Part B
    bed = json.loads(subprocess.check_output(["git", "-C", str(fs), "show", "origin/main:benchmarks/rating/bed/results.json"]))
    gs = [g for g in bed["gauges"] if g["id"].replace("USGS-", "") not in test]
    out["B_n"] = len(gs); out["B_unmapped_states"] = sorted({g["state"] for g in gs if g["state"] not in DIVISION})
    ctx = {"area_km2": np.array([g["areaKm2"] for g in gs], float), "q2": np.array([g["q2"] for g in gs], float),
           "division": np.array([DIVISION.get(g["state"], "other") for g in gs])}
    for name, key in [("B_lnrD", "rD"), ("B_lnrW", "rW")]:
        y = np.log(np.array([g[key] for g in gs], float))
        G = E.Grid(0.01, -4.0, 4.0)
        fl = state_folds([{"state": g["state"]} for g in gs])
        res = Q.analyse(T.FLOOD_BED, ctx, y, G, folds=fl, bootstrap_B=a.B,
                        null_N=a.N, name=f"P26 {name}", grammar=False)
        out[name] = summarise(res, y, {"leads": lead_table(res, fl), "median_ratio": float(np.exp(np.median(y)))})
        print(name, "n", res["n"], "median ratio", round(float(np.exp(np.median(y))), 3), "winner", res["winner"]["terms"],
              res["winner"]["coef"], "sd", round(res["sd_before"], 3), "->", round(res["sd_after"], 3), "leads", out[name]["leads"])
    out["B_rows"] = [{"id": g["id"], "state": g["state"], "division": DIVISION.get(g["state"], "other"), "areaKm2": g["areaKm2"],
                      "q2": g["q2"], "rW": g["rW"], "rD": g["rD"]} for g in gs]
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    Path(a.out).write_text(json.dumps(out, indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o)))
    print("wrote", a.out)


if __name__ == "__main__":
    main()

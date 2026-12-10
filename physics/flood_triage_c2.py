"""Protocol 29 (flood cycle 2 triage, 8 Dec 2026): what in the 23 DEV gauges' errors (FloodSim RT-3 intermediate,
config A = no carve) the compressor can name. Spent DEV data only; leads, not results.
   python physics/flood_triage_c2.py <c2-sites.json made by FloodSim benchmarks/cycles/c2/triage/features.mjs>
"""
from __future__ import annotations
import argparse, json, sys
from pathlib import Path
import numpy as np
from scipy.stats import spearmanr
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from physlib import guards as Q, terms as T, engine as E  # noqa: E402
from physics.flood_triage_p28 import state_folds, summarise, lead_table  # noqa: E402


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("sites"); ap.add_argument("--out", default="results/physics/flood_triage_p29.json")
    ap.add_argument("--B", type=int, default=200); ap.add_argument("--N", type=int, default=49)
    a = ap.parse_args(); S = json.loads(Path(a.sites).read_text())
    y = np.array([s["error"] for s in S], float)
    ctx = {"deficit": [s["deficit"] for s in S], "hidden_m": [s["hidden"] for s in S], "d_flight": [s["D3_10"] for s in S],
           "d_bf": [s["D3bf"] for s in S], "S": [s["slope"] for s in S], "q_top": [s["qtop"] for s in S], "q2": [s["q2"] for s in S],
           "bridge": [s["bridge"] for s in S], "x_gauge": [s["xg"] for s in S], "w_bf": [s["Wm"] or s["W3bf"] for s in S],
           "area_km2": [s["areaKm2"] for s in S]}
    ctx = {k: np.asarray(v, float) for k, v in ctx.items()}
    pick = lambda L, names: [t for t in L if t.name in names]
    terms = (T.FLOOD_C2B + pick(T.FLOOD_RT2, {"hidden_bed", "steep_roughness", "overbank", "bankfull_depth"})
             + pick(T.FLOOD_C2, {"bridge_at_gauge", "scour_below_bridge"}) + pick(T.FLOOD_C1, {"bed_law"}))
    out = {"protocol": "29 (flood cycle 2 triage; DEV only; leads only)", "n": len(S), "median_abs": float(np.median(np.abs(y))),
           "spearman": {k: dict(zip(("rho", "p"), map(float, spearmanr(ctx[k], y)))) for k in ("deficit", "d_flight", "bridge", "S", "d_bf", "area_km2")}}
    fl = state_folds([{"state": s["state"]} for s in S], k=5)
    for name, tl in [("all_terms", terms), ("no_measured", [t for t in terms if t.name not in {"bed_deficit", "hidden_bed"}])]:
        res = Q.analyse(tl, ctx, y, E.Grid(0.02, -10.0, 10.0), folds=fl, bootstrap_B=a.B, null_N=a.N, grammar=False, name=f"P29 {name}")
        out[name] = summarise(res, y, {"leads": lead_table(res, fl), "terms_offered": [t.name for t in tl]})
        print(name, "winner", res["winner"]["terms"], [round(c, 3) if isinstance(c, float) else c for c in res["winner"]["coef"]],
              "sd", round(res["sd_before"], 3), "->", round(res["sd_after"], 3), "bits/reading", round(res["bits_saved_per_reading"], 3),
              "null p", out[name]["null_p"], "leads", out[name]["leads"])
    print("spearman", json.dumps(out["spearman"]))
    out["rows"] = [{k: s[k] for k in ("id", "state", "error", "deficit", "D3_10", "D3bf", "bridge", "slope")} for s in S]
    Path(a.out).parent.mkdir(parents=True, exist_ok=True); Path(a.out).write_text(json.dumps(out, indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o)))
    print("wrote", a.out)


if __name__ == "__main__":
    main()

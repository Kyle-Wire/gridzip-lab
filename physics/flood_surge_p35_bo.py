"""Protocol 35 (storm surge, 10 Dec 2026): first BO + compressor turn for surge (physics/BO-LOOP.md), CPU only.
Protocol 33 named gauge_gradient: the nearest gauge alone is the wrong edge level. Here that lead becomes a switch with
two knobs, BO tunes them on the Sandy marks (DEV), and the compressor reads what is left at BO's best.
  Switch S2 (off = nearest gauge, today's behaviour): edge level = sum(w_i * peak_i) over the complete gauges within
  `reach` km (the nearest always counts, at most 4), w_i = d_i^-power.   Knobs: power 0.25-4, reach 20-150 km.
Pass rule (written before running): KEEP S2 as a lead to build if median |miss| at BO's best is >= 1 in (0.0254 m)
below the nearest-gauge baseline AND the gain stays positive in at least 4 of 5 held-out state folds (knobs picked on
the other four). Sandy is DEV as a whole: this is a fitted score, not a result.
   python physics/flood_surge_p35_bo.py <FloodSim>/benchmarks/surge/data/baseline.json
"""
from __future__ import annotations
import argparse, json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from physlib import engine as E, bo_loop as B  # noqa: E402
from physlib.surge_terms import FLOOD_SURGE  # noqa: E402
from physics.flood_triage_p28 import state_folds  # noqa: E402
from physics.flood_surge_p33 import km, LANDFALL, SOUND_HEAD, SOUND_MOUTH  # noqa: E402

BOUNDS = [[0.25, 4.0], [20.0, 150.0]]


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("baseline"); ap.add_argument("--out", default="results/physics/flood_surge_p35_bo.json")
    ap.add_argument("--budget", type=int, default=12); ap.add_argument("--max-km", type=float, default=60)
    a = ap.parse_args(); base = json.loads(Path(a.baseline).read_text())
    G = {k: g for k, g in json.loads(Path(a.baseline).with_name("sandy-coops-peaks.json").read_text()).items() if g.get("navd") and g.get("complete")}
    M = [m for m in base["marks"] if m["gauge2_km"] <= a.max_km]
    rows, near = [], []
    for m in M:
        nr = sorted((km(m["lat"], m["lon"], g["lat"], g["lon"]), G[k]["peak"]) for k, g in G.items())[:4]
        near.append(nr); (d1, e1), (d2, e2) = nr[0], nr[1]
        south_shore = m["state"] in ("NJ",) or (m["state"] == "NY" and m["lat"] < 40.72 and m["lon"] > -73.95)
        rows.append({"state": m["state"], "meas": e1 - m["err"], "eta1": e1, "eta2": e2, "d1": d1, "d2": d2,
                     "open": float(m["water"] == "open ocean"), "debris": float(m["type"] == "Debris"), "indoors": float(m["indoors"]),
                     "river": float(m["water"] == "tidal river or creek"), "sound": float(m["water"] == "sound"),
                     "head_frac": min(1.0, max(0.0, (SOUND_MOUTH - m["lon"]) / (SOUND_MOUTH - SOUND_HEAD))),
                     "backbay": float(m["water"] == "bay or harbor" and south_shore), "right_of_track": float(m["lat"] > LANDFALL[0]),
                     "d_landfall": km(m["lat"], m["lon"], *LANDFALL), "clipped": 0.0,
                     "poor": float(m["quality"].startswith(("Fair", "Poor", "Unknown")))})
    meas = np.array([r["meas"] for r in rows]); ctx0 = {k: np.array([r[k] for r in rows], float) for k in rows[0] if k not in ("state", "meas")}
    D = np.array([[d for d, _ in nr] for nr in near]); P = np.array([[e for _, e in nr] for nr in near])

    def edge(x):
        p, reach = x; w = np.maximum(D, 0.05) ** -p; w[:, 1:] *= (D[:, 1:] <= reach); return (w * P).sum(1) / w.sum(1)

    def evaluate(x):
        r = meas - edge(x)
        # the gradient term is offered against the blended level: what the blend left of it
        return {"score": float(np.median(np.abs(r))), "residual": r, "ctx": ctx0}

    base_r = meas - P[:, 0]; base_med = float(np.median(np.abs(base_r)))
    terms = [t for t in FLOOD_SURGE if t.name != "gauge_clipped"]; fl = state_folds(rows, k=5)
    out = B.tune_then_compress(evaluate, BOUNDS, terms, E.Grid(0.01, -10.0, 10.0), budget=a.budget, folds=fl, name="P35 surge S2 blend")
    best_r = meas - edge(out["best_x"])
    # held-out states: knobs picked on the other four folds from BO's tried settings
    tried = [h for h in B.tune(evaluate, BOUNDS, budget=a.budget)["history"]]
    folds = []
    for f, tr, te in fl:
        sc = [float(np.median(np.abs(h["residual"][tr]))) for h in tried]; h = tried[int(np.argmin(sc))]
        folds.append({"fold": f, "n": int(len(te)), "x": h["x"], "nearest": float(np.median(np.abs(base_r[te]))),
                      "blend": float(np.median(np.abs(h["residual"][te])))})
    held = sum(1 for f in folds if f["blend"] < f["nearest"])
    gain = base_med - out["best_score"]; keep = gain >= 0.0254 and held >= 4
    by_state = {s: {"n": int(sum(r["state"] == s for r in rows)),
                    "nearest": float(np.median(np.abs(base_r[[r["state"] == s for r in rows]]))),
                    "blend": float(np.median(np.abs(best_r[[r["state"] == s for r in rows]])))} for s in sorted({r["state"] for r in rows})}
    res = {"protocol": "35 (storm surge: BO tunes the gauge blend, compressor reads the rest; DEV only)", "n": len(rows),
           "knobs": ["power", "reach_km"], "bounds": BOUNDS, "budget": a.budget, "best_x": out["best_x"], "on_bound": out["on_bound"],
           "scores": out["scores"], "tried": [h["x"] for h in tried], "nearest_median_abs": base_med, "best_median_abs": out["best_score"],
           "gain_m": gain, "gain_in": gain / 0.0254, "bias_nearest": float(np.median(base_r)), "bias_best": float(np.median(best_r)),
           "held_out_folds": folds, "held_out_better": held, "by_state": by_state, "verdict": "KEEP (lead to build)" if keep else "DROP",
           "compressor": {"named": out["named"], "verdict": out["verdict"], "transfers": out["transfers"],
                          "bits_saved_per_reading": out["bits_saved_per_reading"], "sd_before": out["sd_before"], "sd_after": out["sd_after"],
                          "coef": out["case"]["winner"].get("coef")}}
    print(json.dumps({k: res[k] for k in ("best_x", "on_bound", "nearest_median_abs", "best_median_abs", "gain_in", "bias_best", "held_out_better", "verdict", "by_state", "compressor")}, indent=1, default=float))
    print(json.dumps(folds, default=float)); print("scores", [round(s, 3) for s in out["scores"]], [[round(v, 2) for v in h] for h in res["tried"]])
    Path(a.out).parent.mkdir(parents=True, exist_ok=True); Path(a.out).write_text(json.dumps(res, indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o)))


if __name__ == "__main__":
    main()

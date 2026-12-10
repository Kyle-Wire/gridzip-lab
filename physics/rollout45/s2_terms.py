"""Protocol 45G S2: planted test of the rollout terms, then the S1 curves and the real hurricane track table.
  python physics/rollout45/s2_terms.py planted|s1|hurricane <WindSim dir>   (writes results/physics/rollout45/s2_*.json)"""
import json, sys, warnings
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT))
from physlib import engine as E
from physlib.rollout_terms import ROLLOUT_TERMS
warnings.filterwarnings("ignore")
R = ROOT / "results" / "physics" / "rollout45"
GROW = [t for t in ROLLOUT_TERMS if t.name != "through"]

def name_law(lead, y, prev, step, terms=GROW):
    res = E.run_case(terms, {"lead": lead}, y, E.Grid(step, float(y.min()) - 10 * step, float(y.max()) + 10 * step), prev=prev, max_terms=1)
    w = res["winner"]; return {"law": (w["terms"] or ["none"])[0], "alpha": w.get("alpha", {}), "coef": w.get("coef"),
                               "bits_saved": res["bits_saved_per_reading"], "sd_before": res["sd_before"], "sd_after": res["sd_after"]}

def table(rng, law, starts=30, leads=(4, 8, 12, 16, 20, 24, 32, 40)):
    L = np.tile(np.array(leads, float), starts); n = len(L); prev = np.arange(n) - 1; prev[::len(leads)] = -1
    f = {"none": 0 * L, "drift": 0.05 * L, "walk": 0.32 * np.sqrt(L), "feedback": 0.25 * np.expm1(L / 18), "saturate": 2.0 * -np.expm1(-L / 8)}[law]
    e = np.zeros(n); a = rng.normal(size=n) * 0.35
    for i in range(n): e[i] = a[i] if prev[i] < 0 else 0.6 * e[i - 1] + 0.8 * a[i]      # AR(1) noise along each start
    return L, 1.0 + f + e, prev

if sys.argv[1] == "planted":
    out = {}
    for law in ("none", "drift", "walk", "feedback", "saturate"):
        got = []
        for s in range(20):
            L, y, prev = table(np.random.default_rng(100 + s), law); got.append(name_law(L, y, prev, 0.01)["law"])
        out[law] = {"named": {k: got.count(k) for k in sorted(set(got))}, "right": got.count(law) / 20}
        print(law, out[law], flush=True)
    json.dump(out, open(R / "s2_planted.json", "w"), indent=1)

if sys.argv[1] == "s1":
    out = {}
    for world, key, sub in (("W", "curve_med", slice(0, 120)), ("F", "curve_mean", slice(0, 360))):
        d = json.load(open(R / f"s1_{world}.json"))
        for arm in d[0]["arms"]:
            L, y, prev = [], [], []
            for r in d:
                c = np.array(r["arms"][arm][key])[sub]; idx = np.arange(len(c))[:: max(1, len(c) // 24)]
                prev += [-1] + list(range(len(L), len(L) + len(idx) - 1)); L += list(idx + 1.0); y += list(c[idx])
            y = np.array(y); out[f"{world}_{arm}"] = name_law(np.array(L), y, np.array(prev), max(float(y.std()) / 200, 1e-6))
            print(world, arm, out[f"{world}_{arm}"], flush=True)
    json.dump(out, open(R / "s2_s1.json", "w"), indent=1, default=float)

if sys.argv[1] == "hurricane":
    import csv
    rows = list(csv.DictReader(open(Path(sys.argv[2]) / "hurricane/out/f_test_2023_2024_2025_r8_errors.csv")))
    out = {"source": "WindSim hurricane/out/f_test_2023_2024_2025_r8_errors.csv (2023-25 Atlantic, already spent)", "n_rows": len(rows)}
    keep = [r for r in rows if all(r[k] not in ("", "nan") for k in ("F", "OFCL", "TVCN"))]
    keep.sort(key=lambda r: (r["id"], r["t0"], int(r["lead"])))
    lead = np.array([int(r["lead"]) / 6.0 for r in keep]); prev = np.array([i - 1 if i and (keep[i - 1]["id"], keep[i - 1]["t0"]) == (r["id"], r["t0"]) else -1 for i, r in enumerate(keep)])
    out["n_used"] = len(keep); out["mean_by_lead_km"] = {}
    for who in ("F", "OFCL", "TVCN"):
        y = np.array([float(r[who]) for r in keep]); out[who] = name_law(lead, y, prev, 1.0)
        out["mean_by_lead_km"][who] = {int(h): float(y[lead == h / 6].mean()) for h in (24, 48, 72, 96, 120)}
    ex = np.array([float(r["F"]) - float(r["OFCL"]) for r in keep]); out["excess_F_minus_OFCL"] = name_law(lead, ex, prev, 1.0)
    out["mean_by_lead_km"]["excess"] = {int(h): float(ex[lead == h / 6].mean()) for h in (24, 48, 72, 96, 120)}
    print(json.dumps(out, indent=1, default=float)); json.dump(out, open(R / "s2_hurricane.json", "w"), indent=1, default=float)

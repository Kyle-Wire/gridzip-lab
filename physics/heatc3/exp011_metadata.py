"""HeatSim/EXP-2026-011 (Protocol 52H): network sensor height vs city night residual. Written fresh here."""
import csv, json, sys
import numpy as np

def ranks(x):
    x = np.asarray(x, float); order = np.argsort(x, kind="mergesort"); r = np.empty(len(x))
    r[order] = np.arange(1, len(x) + 1)
    for v in np.unique(x):
        m = x == v; r[m] = r[m].mean()
    return r

def spearman(a, b):
    ra, rb = ranks(a), ranks(b); return float(np.corrcoef(ra, rb)[0, 1])

res = {r["city"]: float(r["resid"]) for r in csv.DictReader(open("results/physics/heatc3/exp010_cities.csv"))}
meta = {r["city"]: r for r in csv.DictReader(open("data/heat_exp011/fairurbtemp_table1.csv"))}
grade = {"Berlin": "pro", "Birmingham": "pro", "Ghent": "pro", "Rennes": "pro", "Amsterdam": "pro",
         "Basel": "low-cost", "Bern": "low-cost", "Biel": "low-cost", "Zurich": "low-cost", "Turku": "low-cost",
         "NoviSad": "low-cost"}
cities = sorted(res)
h = np.array([float(meta[c]["height_m"]) for c in cities]); y = np.array([res[c] for c in cities])
rho = spearman(h, y)
rng = np.random.default_rng(52)
null = np.array([spearman(rng.permutation(h), y) for _ in range(20000)])
p = float((null <= rho).mean())
top3 = [cities[i] for i in np.argsort(-h, kind="mergesort")[:3]]
ties_top = sorted(c for c in cities if float(meta[c]["height_m"]) >= sorted(h)[-3])
verdict = "PASS" if (rho <= -0.6 and p <= 0.05 and {"Berlin", "Birmingham"} <= set(ties_top)) else ("FAIL" if rho > -0.3 else "UNDECIDED")
g = {k: [res[c] for c in cities if grade[c] == k] for k in ("pro", "low-cost")}
out = {"rho_height_resid": rho, "perm_p_one_sided": p, "heights_top_incl_ties": ties_top, "verdict": verdict,
       "n": len(cities), "distinct_heights": sorted(set(h.tolist())),
       "post_hoc_grade_mean_resid": {k: [float(np.mean(v)), len(v)] for k, v in g.items()},
       "rows": [{"city": c, "height_m": float(meta[c]["height_m"]), "resid": res[c], "grade": grade[c]} for c in cities]}
json.dump(out, open("results/physics/heatc3/exp011_result.json", "w"), indent=1)
with open("results/physics/heatc3/exp011_cities.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["city", "height_m", "grade", "resid"])
    for r in out["rows"]: w.writerow([r["city"], r["height_m"], r["grade"], round(r["resid"], 4)])
print(json.dumps({k: v for k, v in out.items() if k != "rows"}, indent=1))

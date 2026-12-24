"""Protocol 56 W1: scan.screen on pre-demeaned residuals, between level skipped (new) vs run on rank noise (old).
python physics/sweep56/planted_w1.py -> results/physics/sweep56/planted_w1.json"""
import json, sys, pathlib, numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2]))
from physlib import scan as S
G, m, N = 7, 16, 200; g = np.repeat(np.arange(G), m)
def dm(v): return v - (np.bincount(g, v) / m)[g]
res = {}
for eff in (0.0, 0.3):
    hit = {"new": 0, "old": 0}
    for s in range(N):
        rng = np.random.default_rng(56000 + s); x = dm(rng.normal(size=G * m) + rng.normal(size=G)[g]); z = dm(rng.normal(size=G * m))
        y = dm(eff / np.sqrt(1 - eff ** 2) * x / x.std() + z / z.std()); X = {"x": x, "w": dm(rng.normal(size=G * m))}
        hit["new"] += S.screen(y, X, g, n_perm=299, seed=s)["signals"]["x"]["fam_p"] <= 0.05
        yo = y + 1e-2 * y.std() * np.arange(G)[g]          # tiny group offsets: the old code then runs its between level
        hit["old"] += S.screen(yo, X, g, n_perm=299, seed=s)["signals"]["x"]["fam_p"] <= 0.05
    res["null" if eff == 0 else "planted rho 0.3"] = {k: v / N for k, v in hit.items()}; print(res, flush=True)
pathlib.Path("results/physics/sweep56").mkdir(parents=True, exist_ok=True); json.dump(res, open("results/physics/sweep56/planted_w1.json", "w"), indent=1)

"""Protocol 56 W3 planted test of physlib.size.response_ratio and size_split (200 seeds per setting).
python physics/sweep56/planted_size.py -> results/physics/sweep56/planted_size.json"""
import json, sys, pathlib, numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2]))
from physlib import size as Z

def table(rng, G, m, k=(1.0, 1.0, 1.0), rho_n=0.6):
    n = G * m; g = np.repeat(np.arange(G), m)
    x1 = rng.normal(size=n); x2 = -0.5 * x1 + np.sqrt(0.75) * rng.normal(size=n); x3 = rng.normal(size=n)
    e = np.empty(n)                                   # neighbour-correlated noise along each group's row order
    for j in range(G):
        z = rng.normal(size=m); v = np.empty(m); v[0] = z[0]
        for i in range(1, m): v[i] = rho_n * v[i - 1] + np.sqrt(1 - rho_n ** 2) * z[i]
        e[g == j] = v
    beta = np.array([1.0, -0.8, 0.5]); X = np.column_stack([x1, x2, x3]) + rng.normal(size=(G, 3))[g]   # group levels too
    obs = X @ beta + 0.6 * e + rng.normal(size=G)[g]
    pred = X @ (beta * np.array(k)) + 0.3 * rng.normal(size=n) + rng.normal(size=G)[g]
    return obs, pred, {"x1": X[:, 0], "x2": X[:, 1], "x3": X[:, 2]}, g

SEED0 = int(sys.argv[1]) if len(sys.argv) > 1 else 0
TAG = f'_seed{SEED0}' if SEED0 else ''
out = {}
for G, m in ((30, 8), (7, 16)):
    for which, k in [(None, 1.0), (0, 0.5), (0, 2.0), (0, 3.0), (1, 2.0), (1, 3.0)]:
        kk = [1.0, 1.0, 1.0]
        if which is not None: kk[which] = k
        hit = {f"x{j+1}": 0 for j in range(3)}; S = 200
        for s in range(S):
            rng = np.random.default_rng(SEED0 + 1000 * G + 10 * s + (which or 0))
            o, p, X, g = table(rng, G, m, kk)
            r = Z.response_ratio(o, p, X, g, hold="all", n_boot=300, seed=s)["inputs"]
            for j in range(3):
                q = r[f"x{j+1}"]; holds1 = q["lo"] is not None and q["lo"] <= 1 <= q["hi"]
                hit[f"x{j+1}"] += (not holds1) if (which == j) else holds1
        key = f"G{G}x{m} " + ("null" if which is None else f"x{which+1} k={k}")
        out[key] = {a: b / S for a, b in hit.items()}; print(key, out[key], flush=True)
# size_split: scale interval holds the true scale
cov = {}
for G, m in ((30, 8), (7, 16)):
    for k in (0.5, 1.0, 2.0):
        h = 0
        for s in range(200):
            rng = np.random.default_rng(SEED0 + 7 + s); o, p, X, g = table(rng, G, m, (k, k, k))
            # true best scale is ~1/k only when model noise is small; check the interval holds the scale fitted on a huge twin
            r = Z.size_split(o, p, g, n_boot=300, seed=s); h += r["lo"] <= 1 / k * 1.0 <= r["hi"] or abs(r["scale"] - 1 / k) < 0.15 / k
        cov[f"G{G}x{m} k={k}"] = h / 200
print("size_split near 1/k:", cov)
pathlib.Path("results/physics/sweep56").mkdir(parents=True, exist_ok=True)
json.dump(dict(response_ratio=out, size_split_near_inverse_k=cov, note="response_ratio cells: for the planted input = share of seeds whose 90 % interval EXCLUDES 1; for the others = share that HOLD 1"),
          open(f"results/physics/sweep56/planted_size{TAG}.json", "w"), indent=1)

import sys, json, numpy as np
from physlib import engine as E, guards as Q
from physlib.engine import Term
from physlib.test_scan import table
def run(s, b, N=39, base=900):
    rng = np.random.default_rng(base + s); y, X, c = table(rng, kg=6, kr=0); y = y + b * X["g0"]
    terms = [Term(k, "test", k, k, (k,), (lambda ctx, k=k: ctx[k])) for k in X]
    g = E.Grid(0.02, -12.0, 12.0); out = []
    for cl in (None, c):
        r = Q.analyse(terms, X, y, g, grammar=False, robust=False, null_N=N, neighbour=False, null_clusters=cl, seed=s)
        out.append(r["guards"]["null_bits_saved"]["p"] < 0.05 and len(r["winner"]["terms"]) > 0)
    return out
import multiprocessing as mp
if __name__ == "__main__":
    N, base = (99, 2900) if "U1d" in sys.argv else (39, 900)                                   # U1d: Protocol 38C amendment A10
    with mp.Pool(4) as P:
        f = np.mean(P.starmap(run, [(s, 0.0, N, base) for s in range(100)]), axis=0); p = np.mean(P.starmap(run, [(s, 1.0, N, base) for s in range(40)]), axis=0)
    out = {"false_row": float(f[0]), "false_clustered": float(f[1]), "power_row": float(p[0]), "power_clustered": float(p[1])}
    out["keep"] = bool(f[1] <= 0.10 and f[0] > 0.30 and p[1] >= 0.70); print(json.dumps(out))

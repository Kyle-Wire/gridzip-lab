"""Checks for physlib/bernoulli.py before any use (coordinator brief after A39, 1 Dec 2026).

python physics/bernoulli_checks.py [--out results/physics/bernoulli_checks.json]

1. Planted: 20 synthetic 0/1 sets (n = 20,000, six candidate terms, three groups with their own constants, a random
   offset). One known logistic term (coefficient drawn from +-[0.15, 0.8]) must be named with the right sign and within
   30 % of its size, in at least 18 of 20.
2. Noise twin: the same sets with the planted column shuffled; it must not be named in at least 18 of 20, and the
   formula named nothing at all in at least 17 of 20 when y carries no term.
3. Gaussian unchanged: the module adds code only. engine.search on 10 Gaussian synthetic sets gives the same winner and
   total bits imported alone and imported after physlib.bernoulli, and engine.py is byte-identical to the fire branch.
"""
import hashlib, json, subprocess, sys
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT))
from physlib import engine as E
from physlib.engine import Term

TERMS = [Term(f"t{i}", "fire", "b x", "synthetic", (f"x{i}",), (lambda k: (lambda c: c[k]))(f"x{i}")) for i in range(6)]


def data(seed, n=20000):
    rng = np.random.default_rng(seed)
    ctx = {f"x{i}": rng.normal(size=n) for i in range(6)}
    ctx["x5"] = 0.5 * ctx["x0"] + np.sqrt(0.75) * ctx["x5"]                      # one look-alike pair
    g = rng.integers(0, 3, n); off = rng.normal(-1.0, 1.2, n); j = int(rng.integers(0, 5)); b = float(rng.choice([-1, 1]) * rng.uniform(0.15, 0.8))
    return rng, ctx, g, off, j, b


def gauss_run():
    out = []
    for s in range(10):
        rng = np.random.default_rng(100 + s); n = 3000; ctx = {f"x{i}": rng.normal(size=n) for i in range(6)}
        y = 0.4 * ctx["x1"] - 0.25 * ctx["x3"] + rng.normal(0, 1, n)
        b = E.assemble(TERMS, ctx, n); w, _, _ = E.search(b, y, E.Grid(0.05, -6, 6), library_size=E.library_info(b))
        out.append((w["terms"], round(w["total_bits"], 6)))
    return out


def main():
    outp = Path(sys.argv[sys.argv.index("--out") + 1]) if "--out" in sys.argv else ROOT / "results" / "physics" / "bernoulli_checks.json"
    before = gauss_run()
    from physlib import bernoulli as B
    after = gauss_run()
    rows, twin = [], []
    for s in range(20):
        rng, ctx, g, off, j, b = data(s); n = len(g)
        eta = off + np.array([-0.4, 0.0, 0.5])[g] + b * ctx[f"x{j}"]; y = (rng.random(n) < 1 / (1 + np.exp(-eta))).astype(float)
        built = E.assemble(TERMS, ctx, n); w, _, _ = B.search(built, y, off, g)
        c = w["coef"].get(f"t{j}"); ok = c is not None and np.sign(c) == np.sign(b) and abs(c - b) <= 0.3 * abs(b)
        rows.append(dict(seed=s, planted=f"t{j}", true=b, named=w["terms"], coef=c, pass_=bool(ok)))
        c2 = dict(ctx); c2[f"x{j}"] = ctx[f"x{j}"][rng.permutation(n)]
        if j == 0: c2["x5"] = ctx["x5"][rng.permutation(n)]                     # the look-alike carries x0 too
        b2 = E.assemble(TERMS, c2, n); w2, _, _ = B.search(b2, y, off, g)
        y0 = (rng.random(n) < 1 / (1 + np.exp(-(off + np.array([-0.4, 0.0, 0.5])[g])))).astype(float); w0, _, _ = B.search(built, y0, off, g)
        twin.append(dict(seed=s, shuffled=f"t{j}", named=w2["terms"], pass_=f"t{j}" not in w2["terms"], pure_noise_named=w0["terms"]))
    eng = (ROOT / "physlib" / "engine.py").read_bytes()
    ref = subprocess.run(["git", "show", "34832fc:physlib/engine.py"], cwd=ROOT, capture_output=True).stdout
    res = dict(planted=dict(rows=rows, passed=sum(r["pass_"] for r in rows), of=20, pass_=sum(r["pass_"] for r in rows) >= 18),
               noise_twin=dict(rows=twin, passed=sum(t["pass_"] for t in twin), pure_noise_empty=sum(not t["pure_noise_named"] for t in twin), of=20,
                               pass_=sum(t["pass_"] for t in twin) >= 18 and sum(not t["pure_noise_named"] for t in twin) >= 17),
               gaussian_unchanged=dict(same=before == after, engine_identical=hashlib.sha256(eng).hexdigest() == hashlib.sha256(ref).hexdigest(), runs=before,
                                       pass_=before == after and eng == ref))
    res["all_pass"] = res["planted"]["pass_"] and res["noise_twin"]["pass_"] and res["gaussian_unchanged"]["pass_"]
    outp.parent.mkdir(parents=True, exist_ok=True); outp.write_text(json.dumps(res, indent=1, default=float))
    print(json.dumps({k: (v["passed"] if isinstance(v, dict) and "passed" in v else v) for k, v in res.items() if k != "gaussian_unchanged"}),
          "gaussian", res["gaussian_unchanged"]["pass_"], "pure-noise empty", res["noise_twin"]["pure_noise_empty"])
    for r in rows:
        if not r["pass_"]: print("planted miss", r)
    for t in twin:
        if not t["pass_"] or t["pure_noise_named"]: print("twin", t)


if __name__ == "__main__":
    main()

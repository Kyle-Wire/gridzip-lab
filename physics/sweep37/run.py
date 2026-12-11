"""Protocol 37 part A: run the compressor and the kept upgrades over every model's residual table.
    python -m physics.sweep37.run [table keys ...]        -> results/physics/sweep37/<key>.json
Report only, spent data only. Written fresh for SPARC / gridzip-lab."""
from __future__ import annotations

import json
import sys
import time
import warnings
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT))
from physlib import engine as E, guards as Q, scan as S  # noqa: E402
from physlib.engine import Term  # noqa: E402
from physics.sweep37 import tables as T  # noqa: E402

OUT = ROOT / "results/physics/sweep37"; OUT.mkdir(parents=True, exist_ok=True)
SERIAL = {"heat_air", "hurricane_along", "hurricane_cross", "flood_sealevel"}      # rows ordered in time inside a group
ENGINE_MAX, BIG = 3000, 20000


def _sub(rng, n, m, c=None):
    if n <= m: return np.arange(n)
    return np.sort(rng.choice(n, m, replace=False))


def engine_pass(t, seed=37):
    """The existing engine on plain input terms: winner, bits saved, old row-shuffle null p beside the clustered one."""
    rng = np.random.default_rng(seed); n = len(t["y"]); ix = _sub(rng, n, ENGINE_MAX)
    y = t["y"][ix]; X = {k: v[ix] for k, v in t["X"].items()}; g = None if t["group"] is None else np.asarray(t["group"])[ix].astype(str)
    sd = float(y.std()) or 1.0; lim = float(np.abs(y).max() * 2 + 10 * sd); grid = E.Grid(sd / 40, -lim, lim)
    terms = [Term(k, t["model"].lower(), k, k, (k,), (lambda ctx, k=k: ctx[k])) for k in X]
    folds = ()
    if g is not None and len(set(g)) >= 3:
        c, G = S._codes(g, len(y)); f = S._folds(c, G, len(y), k=min(5, G), seed=seed)
        folds = [(str(i), np.where(f != i)[0], np.where(f == i)[0]) for i in np.unique(f)]
    kw = dict(grammar=False, robust=True, neighbour=False, folds=folds, name=t["key"], seed=seed)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        res = Q.analyse(terms, X, y, grid, null_N=39, null_clusters=g, bootstrap_B=30 if len(y) <= 1000 else 0, groups=g, **kw)
        built = res["_built"]; L = E.library_info(built)
        row = Q.null_search(built, y, grid, L, N=39, robust=True, seed=seed)
    gd = res["guards"]; bits = res["bits_saved_per_reading"]
    co = res["winner"]["coef"]; co = co if isinstance(co, dict) else dict(zip(["level"] + list(res["winner"]["terms"]), np.atleast_1d(co).tolist()))
    return {"n_used": len(y), "winner": res["winner"]["terms"], "coef": {k: (v if np.isscalar(v) else np.asarray(v).tolist()) for k, v in co.items()},
            "bits_saved_per_reading": bits, "sd_before": res["sd_before"], "sd_after": res["sd_after"],
            "null_p_clustered": gd["null_bits_saved"]["p"], "null_p_row_shuffle": float((1 + sum(v >= bits for v in row)) / (len(row) + 1)),
            "transfers": res.get("transfers"), "holdout": [{k: (float(v) if isinstance(v, (int, float, np.floating)) else str(v)) for k, v in h.items()} for h in res.get("holdout", [])][:8],
            "inclusion": gd.get("inclusion", {}), "bootstrap": {k: v for k, v in (gd.get("bootstrap") or {}).items() if k in ("winner_share", "term_share", "inclusion")},
            "verdict": Q.verdict(res), "_mu_idx": ix.tolist() if len(ix) <= 5000 else None, "_mu": np.asarray(res["_mu"]).tolist()}


def one(key, seed=37):
    t0 = time.time(); b = next(f for f in T.BUILDERS if f.__name__ == key); t = b(); rng = np.random.default_rng(seed)
    y, X, g = t["y"], t["X"], t["group"]; n = len(y); serial = key in SERIAL
    c, G = S._codes(g, n)
    out = {k: t[k] for k in ("key", "model", "title", "what", "unit", "source", "gaps", "group_name", "dropped_rows")}
    out.update(n=n, n_groups=G, n_inputs=len(X), level={"mean": float(y.mean()), "median": float(np.median(y)), "sd": float(y.std()),
                                                         "median_abs": float(np.median(np.abs(y))), "p05": float(np.quantile(y, 0.05)), "p95": float(np.quantile(y, 0.95))})
    # is the level itself different from zero, counting groups not rows?
    if c is not None and G >= 4:
        gm = S._gmean(y[:, None], c, G)[:, 0]; fl = np.array([abs((gm * rng.choice([-1, 1], G)).mean()) for _ in range(1999)])
        out["level"]["p_group_sign_flip"] = float((1 + (fl >= abs(gm.mean())).sum()) / 2000); out["level"]["mean_of_group_means"] = float(gm.mean())
    else:
        fl = np.array([abs((y * rng.choice([-1, 1], n)).mean()) for _ in range(1999)]); out["level"]["p_sign_flip"] = float((1 + (fl >= abs(y.mean())).sum()) / 2000)
    kw = dict(order=t["time"], shift=True) if serial and t["time"] is not None else {}
    out["screen"] = S.screen(y, X, g, n_perm=999 if n <= BIG else 299, seed=seed, **kw) if X else {"signals": {}, "levels": [], "n_groups": G}
    if t["pred"] is not None:        # Bland-Altman contrast: error against the mean of model and measurement
        out["contrast"] = S.role_z(y, t["pred"] - y / 2, g, n_perm=999 if n <= BIG else 299, seed=seed, **kw)
    out["structure_raw"] = S.structure(y, coords=t["coords"] if n <= BIG else None, time=t["time"], groups=g, n_perm=499 if n <= BIG else 99, seed=seed)
    if X:
        try: out["engine"] = engine_pass(t, seed)
        except Exception as ex: out["engine"] = {"error": f"{type(ex).__name__}: {ex}"[:300]}
        ix = _sub(rng, n, BIG); ys = y[ix]; Xs = {k: v[ix] for k, v in X.items()}; gs = None if g is None else np.asarray(g)[ix]
        kws = dict(order=t["time"][ix], shift=True) if kw else {}
        if len(X) >= 2 and n >= 40:
            out["interactions"] = S.interactions(ys, Xs, gs, n_perm=199 if n <= BIG else 99, seed=seed, **kws)
            out["symbolic"] = S.symbolic(ys, Xs, gs, n_perm=199 if n <= BIG else 99, seed=seed, **kws)
        if n >= 60: out["ceiling"] = S.ceiling(y, X, g, seed=seed)
        # what is left after a plain linear fit of the inputs that pass q < 0.10 (left in sample; for the leftover-structure test only)
        keep = [k for k, v in out["screen"]["signals"].items() if v["q"] < 0.10]
        if keep:
            M = np.column_stack([np.ones(n)] + [(X[k] - X[k].mean()) / (X[k].std() + 1e-12) for k in keep]); e = y - M @ np.linalg.lstsq(M, y, rcond=None)[0]
            out["structure_after"] = dict(S.structure(e, coords=t["coords"] if n <= BIG else None, time=t["time"], groups=g, n_perm=499 if n <= BIG else 99, seed=seed),
                                          inputs_removed=keep, sd_after=float(e.std()))
    # points for the charts (at most 4,000)
    ix = _sub(rng, n, 4000); sig = sorted(out["screen"]["signals"].items(), key=lambda kv: (kv[1]["p"], -abs(kv[1]["rho"])))[:6] if X else []
    out["points"] = {"y": y[ix].tolist(), "group": None if g is None else np.asarray(g)[ix].astype(str).tolist(),
                     "coords": None if t["coords"] is None else np.asarray(t["coords"], float)[ix].tolist(),
                     "pred": None if t["pred"] is None else np.asarray(t["pred"], float)[ix].tolist(),
                     "x": {k: X[k][ix].tolist() for k, _ in sig}}
    if key == "heat_air": out["points"]["city"] = np.asarray(t["city"])[ix].tolist()
    out["seconds"] = round(time.time() - t0, 1)
    (OUT / f"{key}.json").write_text(json.dumps(out, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o)))
    top = sorted(out["screen"]["signals"].items(), key=lambda kv: kv[1]["p"])[:3] if X else []
    return f'{key}: n={n} groups={G} {out["seconds"]}s  top=' + ", ".join(f'{k} rho={v["rho"]:+.2f} p={v["p"]:.3f} q={v["q"]:.2f}' for k, v in top) \
        + f' | engine={out.get("engine", {}).get("winner")} p_clu={out.get("engine", {}).get("null_p_clustered")} p_row={out.get("engine", {}).get("null_p_row_shuffle")}'


if __name__ == "__main__":
    import multiprocessing as mp
    keys = sys.argv[1:] or [b.__name__ for b in T.BUILDERS]
    with mp.Pool(min(4, len(keys))) as P:
        for r in P.imap_unordered(one, keys): print(r, flush=True)

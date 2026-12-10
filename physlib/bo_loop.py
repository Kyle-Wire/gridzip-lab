"""BO -> compressor loop (10 Dec 2026; Kyle: Bayesian optimization results must feed the compressor "so we can uncover
the missing pieces"). Written fresh, numpy only. The GP/EI core is the same design as FloodSim
benchmarks/cycles/bo/bo.py (PR 56; sandbox KEEP: 8 runs ~ a 16-run grid), ported here so every model thread can call it.

The loop, one turn:
  1. BO tunes the model's existing knobs (1-3 of them) against the fast-loop score, a few runs at a time.
  2. At BO's best setting, the compressor (engine.run_case) reads the residual left over.
  3. If it names a term that transfers across folds, that term is missing physics: build it as a NEW switch with an off
     setting (off = bit-identical), and next turn BO tunes it with the old knobs.
  4. If it names nothing, the knobs already explain what the data can show; stop adding switches.
  A score that plateaus while the residual still carries a named term is the signature of missing physics; a knob
  whose best value sits on a bound is a second one (the knob is soaking up something else).

Two ways to call it:
  * In-process, when one evaluation is cheap (sandbox, CPU rescoring):
        out = tune_then_compress(evaluate, bounds, terms, grid, budget=8, folds=folds)
    evaluate(x) -> {"score": float (lower is better), "residual": array, "ctx": {name: array}}
  * Across real runs (GPU jobs that take hours): keep a tried.json and ask for one setting at a time:
        python -m physlib.bo_loop suggest tried.json
    {"bounds": [[lo, hi], ...], "log": [false, ...], "tried": [{"x": [...], "score": ...}, ...]} -> {"next": [...]}
    then, once the budget is spent, hand the best run's residuals to compress_at_best().

Never tune on TEST or SEALED events: BO's best is fitted on DEV, so its score there is optimistic by construction.
"""
from __future__ import annotations

import json
import sys
from math import erf, pi, sqrt

import numpy as np

from physlib import engine as E


# ------------------------------------------------------------------------------------------------ Gaussian process
def matern52(A, B, ell):
    d = np.sqrt((((A[:, None, :] - B[None, :, :]) / ell) ** 2).sum(-1)); s = np.sqrt(5) * d
    return (1 + s + s * s / 3) * np.exp(-s)


def fit(X, y):
    """GP on [0,1]-scaled settings; length scale and nugget (seed noise) picked by marginal likelihood on a small grid."""
    X = np.asarray(X, float); y = np.asarray(y, float)
    mu, sd = y.mean(), y.std() + 1e-9; z = (y - mu) / sd; best = None
    for ell in (0.1, 0.2, 0.35, 0.6, 1.0):
        for nug in (1e-4, 1e-2, 0.05, 0.2):
            K = matern52(X, X, ell) + nug * np.eye(len(X))
            try: L = np.linalg.cholesky(K)
            except np.linalg.LinAlgError: continue
            a = np.linalg.solve(L.T, np.linalg.solve(L, z)); nll = 0.5 * z @ a + np.log(np.diag(L)).sum()
            if best is None or nll < best[0]: best = (nll, ell, nug, L, a)
    _, ell, nug, L, a = best
    return dict(X=X, mu=mu, sd=sd, ell=ell, nug=nug, L=L, a=a)


def predict(g, Xs):
    k = matern52(np.asarray(Xs, float), g["X"], g["ell"]); m = k @ g["a"]; v = np.linalg.solve(g["L"], k.T)
    var = np.clip(1 - (v * v).sum(0), 1e-12, None)
    return g["mu"] + g["sd"] * m, g["sd"] * np.sqrt(var)


def expected_improvement(m, s, best):
    z = (best - m) / s; Phi = 0.5 * (1 + np.vectorize(erf)(z / sqrt(2))); phi = np.exp(-z * z / 2) / sqrt(2 * pi)
    return (best - m) * Phi + s * phi


def suggest(X, y, d, rng):
    """Next setting in [0,1]^d. First three: centre, then two opposite quarter points (spread start); then max EI."""
    X = [np.asarray(x, float) for x in X]
    if len(X) < 3:
        if d == 1: return np.array([[0.5], [0.2], [0.8]][len(X)])
        return [np.full(d, 0.5), np.array([0.2, 0.8] + [0.5] * (d - 2)), np.array([0.8, 0.2] + [0.5] * (d - 2))][len(X)]
    g = fit(X, y); C = rng.random((4000, d)); m, s = predict(g, C); mb, _ = predict(g, np.asarray(X))
    return C[np.argmax(expected_improvement(m, s, mb.min()))]


def best_index(X, y):
    """Best tried setting by the GP mean (not the raw minimum, so one lucky seed does not win)."""
    if len(X) < 3: return int(np.argmin(y))
    g = fit(X, y); m, _ = predict(g, np.asarray(X, float)); return int(np.argmin(m))


# --------------------------------------------------------------------------------------------- scaling helpers
def _scaler(bounds, log):
    b = np.asarray(bounds, float); lg = list(log) if log is not None else [False] * len(b)
    tf = lambda v: np.array([np.log(v[i]) if lg[i] else v[i] for i in range(len(v))], float)
    lo, hi = tf(b[:, 0]), tf(b[:, 1])
    to_unit = lambda x: (tf(x) - lo) / (hi - lo)
    def from_unit(u):
        v = lo + np.asarray(u, float) * (hi - lo)
        return [float(np.exp(v[i])) if lg[i] else float(v[i]) for i in range(len(v))]
    return to_unit, from_unit


# ------------------------------------------------------------------------------------------------- the loop
def tune(evaluate, bounds, budget=8, log=None, seed=0, start=()):
    """BO over the knobs. start: settings already run (list of (x, result)) to reuse instead of re-running."""
    to_unit, from_unit = _scaler(bounds, log); d = len(bounds); rng = np.random.default_rng(seed)
    hist = [dict(x=list(map(float, x)), **r) for x, r in start]
    while len(hist) < budget:
        u = suggest([to_unit(h["x"]) for h in hist], [h["score"] for h in hist], d, rng)
        x = from_unit(u); hist.append(dict(x=x, **evaluate(x)))
    i = best_index([to_unit(h["x"]) for h in hist], [h["score"] for h in hist])
    b = np.asarray(bounds, float); xb = np.asarray(hist[i]["x"])
    span = b[:, 1] - b[:, 0]; on_bound = [bool(v) for v in (np.minimum(xb - b[:, 0], b[:, 1] - xb) <= 0.02 * span)]
    return dict(best=hist[i], best_i=i, history=hist, on_bound=on_bound)


def compress_at_best(residual, ctx, terms, grid, folds=(), max_terms=3, name="", prev=None):
    """Compressor on the residual left at BO's best. terms: a list, or a function of ctx (e.g. terms.flood_terms)."""
    tl = terms(ctx) if callable(terms) else terms
    res = E.run_case(tl, ctx, np.asarray(residual, float), grid, folds, max_terms=max_terms, name=name, prev=prev)
    named = res["winner"]["terms"]
    if named and res["transfers"] is not False:
        verdict = "MISSING PHYSICS: build " + ", ".join(named) + " as a new switch (off = bit-identical), then BO tunes it"
    elif named:
        verdict = "NAMED but did not transfer across folds: " + ", ".join(named) + " (treat as a lead, not a switch)"
    else:
        verdict = "NOTHING NAMED: the knobs explain what these data can show"
    return dict(named=named, verdict=verdict, transfers=res["transfers"],
                bits_saved_per_reading=res["bits_saved_per_reading"], sd_before=res["sd_before"],
                sd_after=res["sd_after"], case=E.public(res))


def tune_then_compress(evaluate, bounds, terms, grid, budget=8, folds=(), log=None, max_terms=3, name="", seed=0,
                       prev=None):
    """One turn of the loop: BO tunes the knobs, then the compressor reads the residual at BO's best."""
    t = tune(evaluate, bounds, budget=budget, log=log, seed=seed)
    best = t["best"]
    c = compress_at_best(best["residual"], best["ctx"], terms, grid, folds=folds, max_terms=max_terms, name=name, prev=prev)
    scores = [h["score"] for h in t["history"]]
    return dict(best_x=best["x"], best_score=best["score"], scores=scores, on_bound=t["on_bound"],
                named=c["named"], verdict=c["verdict"], transfers=c["transfers"],
                bits_saved_per_reading=c["bits_saved_per_reading"], sd_before=c["sd_before"], sd_after=c["sd_after"],
                case=c["case"])


if __name__ == "__main__":
    if len(sys.argv) != 3 or sys.argv[1] != "suggest":
        sys.exit("use: python -m physlib.bo_loop suggest tried.json")
    spec = json.load(open(sys.argv[2])); to_unit, from_unit = _scaler(spec["bounds"], spec.get("log"))
    X = [to_unit(t["x"]) for t in spec["tried"]]; y = [t["score"] for t in spec["tried"]]
    u = suggest(X, y, len(spec["bounds"]), np.random.default_rng(len(X)))
    out = {"next": from_unit(u), "tried": len(X)}
    if len(X) >= 3: out["best_so_far"] = spec["tried"][best_index(X, y)]["x"]
    print(json.dumps(out))

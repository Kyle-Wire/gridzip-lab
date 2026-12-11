"""Input-uncertainty step (10 Dec 2026): before adding physics for a large residual, ask how much of it the inputs
alone could produce with the engine held fixed.

input_budget(model, inputs, spreads, obs) perturbs the dominant inputs (terrain height, cover fraction, roof drainage,
roughness ...) by their stated uncertainty, reruns the engine (or a cheap stand-in for it) and compares the spread of
the answer with the residual. Nothing is fitted. The engine thread supplies `model`; this file holds no engine code.
"""
from __future__ import annotations
import numpy as np


def _draw(rng, base, spec):
    base = np.asarray(base, float)
    if callable(spec): return np.asarray(spec(rng, base), float)
    if isinstance(spec, tuple) and spec[0] == "rel": return base * (1.0 + rng.normal(0.0, spec[1], base.shape))
    if isinstance(spec, tuple) and spec[0] == "shared": return base + rng.normal(0.0, spec[1])       # one error shared by all sites (a datum, a bias)
    return base + rng.normal(0.0, float(spec), base.shape)


def input_budget(model, inputs, spreads, obs, n=64, seed=0, cover=0.5):
    """model(dict of arrays) -> prediction per site.  spreads: {input: sd | ("rel", fraction) | ("shared", sd) | f(rng, base)}.

    Returns, per site and pooled: the spread of the prediction from input uncertainty alone, the residual of the base
    run, the share of squared residual the inputs can account for (mean input variance over mean squared residual,
    capped at 1), each input's share of that variance (one at a time), and a verdict:
      share >= cover        -> "inputs first": better inputs come before new physics
      share <  cover        -> "structure remains": the residual is larger than input uncertainty explains
    """
    rng = np.random.default_rng(seed); obs = np.asarray(obs, float); base = np.asarray(model({k: np.asarray(v, float) for k, v in inputs.items()}), float); res = base - obs
    allp = np.array([model({k: (_draw(rng, v, spreads[k]) if k in spreads else np.asarray(v, float)) for k, v in inputs.items()}) for _ in range(n)], float); sd = allp.std(0, ddof=1)
    one = {}
    for k in spreads:
        p = np.array([model({j: (_draw(rng, v, spreads[k]) if j == k else np.asarray(v, float)) for j, v in inputs.items()}) for _ in range(max(16, n // 2))], float); one[k] = float(p.var(0, ddof=1).mean())
    tot = sum(one.values()) or 1.0; msr = float(np.mean(res ** 2)); share = float(min(1.0, np.mean(sd ** 2) / msr)) if msr > 0 else 1.0
    inside = float(np.mean(np.abs(res) <= 2 * sd)); mean_shift = float(np.mean(allp.mean(0) - base))
    return dict(n_sites=len(obs), draws=n, rmse=float(np.sqrt(msr)), bias=float(res.mean()), input_sd=float(np.sqrt(np.mean(sd ** 2))), share=share, inside_2sd=inside, mean_shift=mean_shift,
                by_input={k: v / tot for k, v in sorted(one.items(), key=lambda kv: -kv[1])}, site_sd=sd.tolist(), residual=res.tolist(),
                verdict="inputs first" if share >= cover else "structure remains")

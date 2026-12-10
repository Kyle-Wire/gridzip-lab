"""Protocol 32: tidal (sunny-day) flooding terms.
Step 1 (synthetic): python -m physics.tidal32 plant > results/physics/tidal32_plant.json
Step 2 (real, no flood model run): python -m physics.tidal32 real <rows.csv> > results/physics/tidal32_real.json
  rows.csv = one row per sensor and dry-weather high tide (FloodSim benchmarks/tidal/triage), r = measured depth minus
  the still-water line depth (gauge high water minus the sensor's fitted onset), the zeroth "model".
Pass rule for step 1 (fixed in PROTOCOL-32 before running): the planted term is the first winner in >= 4 of 5 seeds
for every term, and with nothing planted no physics term is named in >= 4 of 5 seeds.
"""
import csv
import json
import sys

import numpy as np

from physlib import engine as E, guards as Q
from physlib.engine import Term
from physlib.tidal_terms import FLOOD_TIDAL

WG = (0.01, -30, 30)


def ctx_for(rng, n):
    u = rng.uniform
    ex = np.maximum(0, u(-0.1, 0.6, n)); U = u(0, 14, n); th = u(0, 2 * np.pi, n)
    return dict(near_onset=(u(0, 1, n) < 0.5).astype(float), excess=ex, surge=u(-0.2, 0.7, n), hours_above=u(0, 4, n) * (ex > 0),
                wind_e2=U ** 2 * np.sin(th), wind_n2=U ** 2 * np.cos(th), prev_flood=(u(0, 1, n) < 0.3).astype(float),
                prev_low_anom=u(-0.4, 0.5, n), pred_anom=u(-0.3, 0.4, n), doy=u(0, 365, n), years=u(0, 5, n),
                rain_before=(u(0, 1, n) < 0.15).astype(float), lag_h=u(-0.5, 1.5, n))


def decoys(ctx, rng, n, grp):
    k = int(grp.max()) + 1
    ctx["grp_off"] = np.eye(k)[grp][:, 1:]; ctx["decoy"] = rng.standard_normal(n)
    return [Term("grp_off", "flood", "group offsets", "decoy", ("grp_off",), lambda c: c["grp_off"], physics=False),
            Term("decoy", "flood", "noise column", "decoy", ("decoy",), lambda c: c["decoy"])]


def plant(seeds=5, n=240):
    res = {}
    for p in [t.name for t in FLOOD_TIDAL] + [None]:
        wins = []
        for s in range(seeds):
            rng = np.random.default_rng(100 * s + 32); ctx = ctx_for(rng, n); grp = np.repeat(np.arange(12), n // 12)
            lib = list(FLOOD_TIDAL) + decoys(ctx, rng, n, grp); y = rng.standard_normal(n)
            if p:
                x = np.asarray(next(t for t in FLOOD_TIDAL if t.name == p).build(ctx), float)
                x = x if x.ndim == 1 else x[:, 0]
                y = y + (x - x.mean()) / (x.std() + 1e-12)
            wins.append(Q.analyse(lib, ctx, y, E.Grid(*WG), grammar=False, neighbour=False)["winner"]["terms"])
        ok = sum(1 for w in wins if w and w[0] == p) if p else sum(1 for w in wins if not [x for x in w if x != "grp_off"])
        res[p or "none"] = dict(winners=wins, hits=ok, of=seeds, pass_=ok >= seeds - 1); print(p, ok, "/", seeds, wins, file=sys.stderr)
    res["PASS"] = all(v["pass_"] for v in res.values()); print(json.dumps(res, indent=1))


def real(path):
    R = list(csv.DictReader(open(path))); n = len(R); f = lambda k: np.array([float(r[k]) for r in R])
    sens = sorted({r["sid"] for r in R}); grp = np.array([sens.index(r["sid"]) for r in R])
    ctx = {k: f(k) for k in ("near_onset", "excess", "surge", "hours_above", "wind_e2", "wind_n2", "prev_flood", "prev_low_anom", "pred_anom", "doy", "years", "rain_before", "lag_h")}
    y = f("r"); rng = np.random.default_rng(32)
    lib = list(FLOOD_TIDAL) + decoys(ctx, rng, n, grp)
    folds = [(sens[k], np.where(grp != k)[0], np.where(grp == k)[0]) for k in range(len(sens))]
    res = Q.analyse(lib, ctx, y, E.Grid(0.002, -2, 2), grammar=False, neighbour=False, groups=grp, folds=folds, null_N=20, bootstrap_B=0, name="tidal still-water misses")
    out = E.public(res); out["verdict"] = Q.verdict(res); out["n"] = n; out["sensors"] = sens
    print(json.dumps(out, indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o)))


if __name__ == "__main__":
    plant() if sys.argv[1] == "plant" else real(sys.argv[2])

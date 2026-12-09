"""Protocol 31 step 1: can the compressor name each pluvial term (physlib/pluvial_terms.py) when it is planted, and
does it stay quiet when nothing is planted?  Synthetic only; CPU, minutes.
python -m physics.pluvial31 > results/physics/pluvial31.json

n = 240 readings in 12 groups (sites); ctx drawn from plausible ranges; library = the pluvial terms plus two decoys
(group offsets and a random column).  Plant: y = 1.0 sd-unit x term (standardised) + N(0, 1).
Pass (fixed in PROTOCOL-31 before running): the planted term is the first winner in >= 4 of 5 seeds for every term,
and the no-plant run names no physics term in >= 4 of 5 seeds.
"""
import json
import sys

import numpy as np

from physlib import engine as E, guards as Q
from physlib.engine import Term
from physlib.pluvial_terms import FLOOD_PLUVIAL

WG = (0.01, -30, 30)   # wide: area-ratio terms are heavy-tailed


def ctx_for(rng, n):
    u = rng.uniform
    return dict(i_peak=u(10, 90, n), i_real=u(25, 60, n), i_model=np.full(n, 70.0), p_gauge=u(0.03, 0.15, n),
                p_model=u(0.03, 0.15, n), a_contrib=10 ** u(2.5, 4.5, n), a_pond=10 ** u(1.5, 3.5, n), h_spill=u(0.05, 0.8, n),
                combined=(u(0, 1, n) < 0.5).astype(float), year_built=u(1890, 2015, n), s_up=10 ** u(-3, -1, n),
                gap_m=u(0.5, 4, n), cell_m=np.full(n, 2.0), eta_tail=u(-1, 2, n), z_outfall=u(-0.5, 2, n),
                api5=u(0, 0.08, n), api5_normal=np.full(n, 0.02), pervious=u(0, 0.7, n),
                autumn=(u(0, 1, n) < 0.25).astype(float), canopy=u(0, 0.6, n), spacing_real=u(30, 200, n),
                spacing_model=np.full(n, 60.0))


def main(seeds=5, n=240):
    res = {}
    for plant in [t.name for t in FLOOD_PLUVIAL] + [None]:
        wins = []
        for s in range(seeds):
            rng = np.random.default_rng(100 * s + 31)
            ctx = ctx_for(rng, n)
            grp = np.repeat(np.arange(12), n // 12)
            ctx["grp_off"] = np.eye(12)[grp][:, 1:]
            ctx["decoy"] = rng.standard_normal(n)
            lib = list(FLOOD_PLUVIAL) + [Term("grp_off", "flood", "group offsets", "decoy", ("grp_off",), lambda c: c["grp_off"], physics=False),
                                         Term("decoy", "flood", "noise column", "decoy", ("decoy",), lambda c: c["decoy"])]
            y = rng.standard_normal(n)
            if plant:
                t = next(t for t in FLOOD_PLUVIAL if t.name == plant)
                x = np.asarray(t.build(ctx), float).ravel()
                y = y + (x - x.mean()) / (x.std() + 1e-12)
            r = Q.analyse(lib, ctx, y, E.Grid(*WG), grammar=False, neighbour=False)
            wins.append(r["winner"]["terms"])
        ok = sum(1 for w in wins if w and w[0] == plant) if plant else sum(1 for w in wins if not [x for x in w if x != "grp_off"])
        res[plant or "none"] = dict(winners=wins, hits=ok, of=seeds, pass_=ok >= seeds - 1)
        print(plant, ok, "/", seeds, wins, file=sys.stderr)
    res["PASS"] = all(v["pass_"] for v in res.values())
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()

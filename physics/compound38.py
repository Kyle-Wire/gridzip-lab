"""Protocol 38 step 1: can the compressor name each compound-flood term (physlib/compound_terms.py) when it is planted,
and does it stay quiet when nothing is planted?  Synthetic only; CPU, minutes.
python -m physics.compound38 > results/physics/compound38.json

n = 240 readings in 12 groups (sites); ctx drawn from plausible ranges; library = the compound terms plus two decoys
(group offsets and a random column).  Plant: y = 1.0 sd-unit x term (standardised) + N(0, 1).
Pass (fixed in PROTOCOL-38 before running): the planted term is the first winner in >= 4 of 5 seeds for every term,
and the no-plant run names no physics term in >= 4 of 5 seeds.
"""
import json
import sys

import numpy as np

from physlib import engine as E, guards as Q
from physlib.engine import Term
from physlib.compound_terms import FLOOD_COMPOUND

WG = (0.01, -30, 30)


def ctx_for(rng, n):
    u = rng.uniform
    return dict(eta_rain=u(-0.8, 1.8, n), eta_peak=u(0.6, 2.2, n), eta_start=u(-0.8, 1.8, n), z_outfall=u(-0.8, 1.5, n),
                z_low=u(0.6, 2.4, n), z_trunk=u(-0.5, 2.0, n), z_ground=u(0.8, 4.0, n), pocket=(u(0, 1, n) < 0.3).astype(float),
                p_model=u(0.01, 0.12, n), a_contrib=10 ** u(2.5, 4.5, n), a_pond=10 ** u(1.5, 3.5, n),
                lag_h=u(-12, 12, n), h_rain_only=u(0, 0.6, n) * (u(0, 1, n) < 0.7), h_tide_only=u(0, 0.6, n) * (u(0, 1, n) < 0.6),
                i_peak=u(5, 90, n), i_cap=u(10, 45, n), t_burst_h=u(0.25, 3, n), eta_river=u(-0.5, 2.5, n),
                f_offsite=u(0, 1, n), eta_gauge=u(0.6, 2.2, n), eta_edge=u(0.6, 2.2, n), wind_ms=u(0, 25, n),
                fetch_m=10 ** u(2.5, 4.3, n), bay_depth_m=u(1, 8, n), pervious=u(0, 0.7, n),
                early_peak=(u(0, 1, n) < 0.3).astype(float))


def main(seeds=5, n=240):
    res = {}
    for plant in [t.name for t in FLOOD_COMPOUND] + [None]:
        wins = []
        for s in range(seeds):
            rng = np.random.default_rng(100 * s + 38)
            ctx = ctx_for(rng, n)
            grp = np.repeat(np.arange(12), n // 12)
            ctx["grp_off"] = np.eye(12)[grp][:, 1:]
            ctx["decoy"] = rng.standard_normal(n)
            lib = list(FLOOD_COMPOUND) + [Term("grp_off", "flood", "group offsets", "decoy", ("grp_off",), lambda c: c["grp_off"], physics=False),
                                          Term("decoy", "flood", "noise column", "decoy", ("decoy",), lambda c: c["decoy"])]
            y = rng.standard_normal(n)
            if plant:
                t = next(t for t in FLOOD_COMPOUND if t.name == plant)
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

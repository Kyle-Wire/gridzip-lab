"""Protocol 25 step 1: can the compressor name each audit term (physlib/audit_terms.py) when it is planted, and does it
stay quiet when nothing is planted?  Synthetic only; CPU, minutes.  python -m physics.audit25 > results/physics/audit25.json

Per domain: n = 240 readings in 12 groups; ctx drawn from plausible ranges; library = that domain's audit terms
plus two decoys (a plain group offset and a random column).  Plant: y = 1.0 sd-unit x term (standardised) + N(0, 1).
Pass (fixed in PROTOCOL-25 before running): planted term is the first winner in >= 4 of 5 seeds for every term, and
the no-plant run names no physics term in >= 4 of 5 seeds per domain.
"""
import json
import sys

import numpy as np

from physlib import engine as E, guards as Q
from physlib.audit_terms import AUDIT
from physlib.engine import Term

WG = (0.01, -8, 8)


def ctx_for(dom, rng, n):
    u = rng.uniform
    if dom == "flood":
        return dict(v_bridge=u(0.5, 3.0, n), x_bridge=u(0, 3000, n), l_back=u(500, 5000, n), eta_model=u(0, 6, n),
                    z_soffit=u(2, 8, n), h_normal_bf=u(1, 3, n), h_gvf_bf=u(1, 5, n), slope=10 ** u(-4, -1.5, n),
                    depth=u(1, 6, n), n_model=np.full(n, 0.035), q_in=u(100, 1000, n), q_gauge=None, width=u(5, 80, n))
    if dom == "fire":
        return dict(m_herb=u(0.3, 1.5, n), irrigated=(u(0, 1, n) < 0.3).astype(float), green_share=u(0, 1, n),
                    low_growth_h=rng.integers(0, 24, n).astype(float), night_low_vpd=(u(0, 1, n) < 0.4).astype(float),
                    ign_burnable=u(0, 1, n))
    return dict(tau_local=u(0.5, 0.8, n), wall_cells=u(0.5, 12, n), y1plus=10 ** u(1, 3.5, n), nut_ratio=10 ** u(0, 1.5, n),
                avg_sigma_rel=u(0, 0.2, n))


def main(seeds=5, n=240):
    out = {}
    for dom, terms in AUDIT.items():
        res = {}
        for plant in [t.name for t in terms] + [None]:
            wins = []
            for s in range(seeds):
                rng = np.random.default_rng(100 * s + 7)
                ctx = ctx_for(dom, rng, n)
                if dom == "flood":
                    ctx["q_gauge"] = ctx["q_in"] * (1 - rng.uniform(-0.05, 0.15, n))
                grp = np.repeat(np.arange(12), n // 12)
                ctx["grp_off"] = np.eye(12)[grp][:, 1:]
                ctx["decoy"] = rng.standard_normal(n)
                lib = list(terms) + [Term("grp_off", dom, "group offsets", "decoy", ("grp_off",), lambda c: c["grp_off"], physics=False),
                                     Term("decoy", dom, "noise column", "decoy", ("decoy",), lambda c: c["decoy"])]
                y = rng.standard_normal(n)
                if plant:
                    t = next(t for t in terms if t.name == plant)
                    x = np.asarray(t.build(ctx), float).ravel()
                    y = y + (x - x.mean()) / (x.std() + 1e-12)
                r = Q.analyse(lib, ctx, y, E.Grid(*WG), grammar=False, neighbour=False)
                wins.append(r["winner"]["terms"])
            if plant:
                ok = sum(1 for w in wins if w and w[0] == plant)
            else:
                ok = sum(1 for w in wins if not [x for x in w if x not in ("grp_off",)])
            res[plant or "none"] = dict(winners=wins, hits=ok, of=seeds, pass_=ok >= seeds - 1)
            print(dom, plant, ok, "/", seeds, wins, file=sys.stderr)
        out[dom] = res
    out["PASS"] = all(v["pass_"] for d in AUDIT for v in out[d].values())
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()

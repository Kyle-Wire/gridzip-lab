"""Protocol 20 part W: do the literature's LBM wall failure modes (wall-shear deficit beside walls, too little mixing
into the lee) match the contrast error of Protocol 18?

python physics/research_wind.py [--seeds 10]
Reuses Protocol 18's data and search (physics/contrast_fields.py) and adds three wall-side terms (PROTOCOL-20.md).
Writes results/physics/research_wind.json. Written fresh for SPARC / gridzip-lab.
"""
import argparse, json, sys
from pathlib import Path

import numpy as np
from scipy import ndimage

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "physics"))
from physlib import terms as T  # noqa: E402
from physlib.engine import Term  # noqa: E402
import lateral_fields as LF  # noqa: E402
import contrast_fields as CF  # noqa: E402

PHYS = ROOT / "results" / "physics"
SIDE = T.WIND_WALL
SIDE_NAMES = [t.name for t in SIDE]


def sides_at(top, o, dx, xy):
    solid = top > 0
    dist, idx = ndimage.distance_transform_edt(~solid, return_indices=True)
    nx, ny = top.shape; out = {k: [] for k in SIDE_NAMES + ["wall_cells_r"]}
    for x, y in xy:
        i = int(np.clip((x - o[0]) // dx, 0, nx - 1)); j = int(np.clip((y - o[1]) // dx, 0, ny - 1))
        v = np.array([idx[0, i, j] - i, idx[1, i, j] - j], float); d = float(min(dist[i, j], 20))
        n = v / np.linalg.norm(v) if np.linalg.norm(v) > 0 else np.zeros(2); w = np.exp(-d / 4.0)
        out["side_wall"].append(w * abs(n[1])); out["lee_wall"].append(w * max(0.0, -n[0]))
        out["front_wall"].append(w * max(0.0, n[0])); out["wall_cells_r"].append(d)
    return {k: np.array(v, float) for k, v in out.items()}


def build_sides():
    D = 0.2; cs = (-0.4, 0.0, 0.4)
    top, o, dx = CF.grid_map([(a, b) for a in cs for b in cs], D / 2, D, ((-1.0, 1.8), (-0.9, 0.9)), D / 16)
    p = np.genfromtxt(PHYS / "f3s6_R0_points.csv", delimiter=",", names=True); C = sides_at(top, o, dx, np.column_stack([p["x"], p["y"]]))
    H = 0.1; cs = (-0.2, 0.0, 0.2)
    top, o, dx = CF.grid_map([(a, b) for a in cs for b in cs], H / 2, H, ((-0.5, 0.9), (-0.45, 0.45)), H / 16)
    p = np.genfromtxt(PHYS / "t21_1H_points.csv", delimiter=",", names=True); Tt = sides_at(top, o, dx, np.column_stack([p["x"], p["y"]]))
    h = np.load(PHYS / "caseE_heights.npz"); o, dx = h["origin_xy"], float(h["dx"]); parts = []
    for d, wd in zip("NESW", (0.0, 90.0, 180.0, 270.0)):
        p = np.genfromtxt(PHYS / f"caseE_{d}_points.csv", delimiter=",", names=True)
        xy = (np.column_stack([p["x_east"], p["y_north"]]) / 250) @ CF.rot(wd).T; parts.append(sides_at(h[d], o, dx, xy))
    E = {k: np.concatenate([q[k] for q in parts]) for k in parts[0]}
    return {k: np.concatenate([C[k], Tt[k], E[k]]) for k in C}


def coef(res, name):
    """Sum of the winner's coefficients on terms that are exactly `name` (grammar shapes of it are listed separately)."""
    co = res["winner"]["coef"]
    items = co.items() if isinstance(co, dict) else zip(res["winner"]["terms"], co)
    tot = 0.0
    for t, c in items:
        if t == name: tot += float(np.sum(np.asarray(c, float)))
    return tot


def shapes(res, name):
    co = res["winner"]["coef"]
    items = co.items() if isinstance(co, dict) else zip(res["winner"]["terms"], co)
    return {t: c for t, c in items if name in t}


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--seeds", type=int, default=10); a = ap.parse_args()
    ctx, r, site = CF.build(); s = build_sides()
    assert np.allclose(s["wall_cells_r"], ctx["wall_cells"]), "wall distance differs from Protocol 18"
    for k in SIDE_NAMES: ctx[k] = s[k]
    n = len(r); fo = CF.folds(site); lib = T.WIND + CF.GEO + CF.SRC + SIDE
    syn = []
    for sd in range(a.seeds):
        w = LF.search(lib, ctx, np.random.default_rng(2000 + sd).normal(0, r.std(), n))["winner"]["terms"]
        syn.append([t for t in w if any(k in t for k in SIDE_NAMES)])
    silent = sum(not f for f in syn)
    res = LF.search(lib, ctx, r, fo, full=True, name="P18 library + wall sides")
    print("winner", res["winner"]["terms"], res["winner"]["coef"], flush=True)
    boot = LF.boot_inputs(res, r); rule = CF.pays(res, boot, SIDE_NAMES + ["wall_cells"])
    for k in SIDE_NAMES: rule[k]["coef"] = coef(res, k); rule[k]["shapes"] = shapes(res, k)
    m1 = rule["side_wall"]["pays"] and rule["side_wall"]["coef"] > 0
    m2 = rule["lee_wall"]["pays"] and rule["lee_wall"]["coef"] < 0
    reading = "untrustworthy" if silent < 9 else ("W1 match" if (m1 or m2) else "W2 no match")
    near = s["wall_cells_r"] < 4; desc = {}
    for k in SIDE_NAMES:                                        # dominant side among near-wall points
        dom = near & (s[k] >= np.max([s[q] for q in SIDE_NAMES], axis=0))
        desc[k] = {"n": int(dom.sum()), "mean_ln_err": float(r[dom].mean()) if dom.any() else None,
                   "by_site": {st: int((dom & (site == st)).sum()) for st in CF.SITES}}
    desc["far (>= 4 cells)"] = {"n": int((~near).sum()), "mean_ln_err": float(r[~near].mean())}
    print("silent", silent, "winner", res["winner"]["terms"], reading, json.dumps(desc), flush=True)
    out = {"protocol": "physics/PROTOCOL-20.md part W", "n": n, "synthetic": {"silent": silent, "runs": syn, "passed": silent >= 9},
           "search": LF._sum(res), "rule": rule, "reading": reading, "near_wall_by_side": desc,
           "ctx_sides": {k: s[k].tolist() for k in SIDE_NAMES}, "site": site.tolist(), "r": r.tolist(),
           "lp": ctx["lp"].tolist(), "wall_cells": ctx["wall_cells"].tolist()}
    (PHYS / "research_wind.json").write_text(json.dumps(out, indent=1, default=float))


if __name__ == "__main__":
    main()

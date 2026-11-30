"""Protocol 18: what drives the LBM's contrast error across AIJ Case C, Tominaga 2021 (1H) and AIJ Case E.

python physics/contrast_fields.py [--seeds 10]
Reads results/physics/f3s6_R0_points.csv, t21_1H_points.csv, caseE_<N|E|S|W>_points.csv and caseE_heights.npz
(Case E's column tops per wind direction, flow frame, voxelised from the run's STL at 0.95 m full scale).
Writes results/physics/contrast_fields.json.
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

PHYS = ROOT / "results" / "physics"
GEO = [
    Term("d_up", "wind", "b · d_up / H", "distance to the first upwind building (wake recovery)", ("d_up",), lambda c: c["d_up"]),
    Term("h_up", "wind", "b · H_up / H", "the tallest building just upwind shelters the point", ("h_up",), lambda c: c["h_up"]),
    Term("open_up", "wind", "b · open fraction of the upwind ray", "exposure to the approaching flow", ("open_up",), lambda c: c["open_up"]),
    Term("gap_cells", "wind", "b · open width / dx", "how many cells resolve the passage across the flow", ("gap_cells",), lambda c: c["gap_cells"]),
    Term("wall_cells", "wind", "b · wall distance / dx", "how many cells separate the point from the nearest wall", ("wall_cells",), lambda c: c["wall_cells"]),
]
SRC = [Term("src_T", "wind", "δ · [T21]", "dataset offset (2D mean vector)", ("src_T",), lambda c: c["src_T"]),
       Term("src_E", "wind", "δ · [Case E]", "dataset offset (Case E)", ("src_E",), lambda c: c["src_E"])]
GEO_NAMES = [t.name for t in GEO]
SITES = ("C", "T", "E")


def grid_map(blocks, half, height, dom, dx):
    """Column tops for square blocks centred at `blocks` (flow frame)."""
    xc = np.arange(dom[0][0] + dx / 2, dom[0][1], dx); yc = np.arange(dom[1][0] + dx / 2, dom[1][1], dx)
    X, Y = np.meshgrid(xc, yc, indexing="ij"); top = np.zeros(X.shape)
    for bx, by in blocks:
        top[(np.abs(X - bx) < half) & (np.abs(Y - by) < half)] = height
    return top, np.array([dom[0][0], dom[1][0]]), dx


def terms_at(top, o, dx, H, xy):
    """Geometry terms at points xy (flow frame, wind along +x) from a column-top map."""
    solid = top > 0
    wall = ndimage.distance_transform_edt(~solid)                   # cells to the nearest solid column
    nx, ny = top.shape
    out = {k: [] for k in GEO_NAMES}
    for x, y in xy:
        i = int(np.clip((x - o[0]) // dx, 0, nx - 1)); j = int(np.clip((y - o[1]) // dx, 0, ny - 1))
        ray = solid[:i, j][::-1]                                     # upwind, nearest first
        k = int(np.argmax(ray)) if ray.any() else None
        out["d_up"].append(min((k + 0.5) * dx / H, 10.0) if k is not None else 10.0)
        n3 = max(1, int(round(3 * H / dx))); n5 = max(1, int(round(5 * H / dx)))
        out["h_up"].append(float(top[max(0, i - n3):i, j].max() / H) if i > 0 else 0.0)
        out["open_up"].append(float(1 - solid[max(0, i - n5):i, j].mean()) if i > 0 else 1.0)
        col = solid[i]; up = next((m for m in range(j, ny) if col[m]), ny); dn = next((m for m in range(j, -1, -1) if col[m]), -1)
        out["gap_cells"].append(float(min(up - dn - 1, 40)))
        out["wall_cells"].append(float(min(wall[i, j], 20)))
    return {k: np.array(v, float) for k, v in out.items()}


def site_C():
    p = np.genfromtxt(PHYS / "f3s6_R0_points.csv", delimiter=",", names=True)
    D = 0.2; cs = (-0.4, 0.0, 0.4)
    top, o, dx = grid_map([(a, b) for a in cs for b in cs], D / 2, D, ((-1.0, 1.8), (-0.9, 0.9)), D / 16)
    return terms_at(top, o, dx, D, np.column_stack([p["x"], p["y"]])), p["vs_pred"], p["vs_obs"]


def site_T():
    p = np.genfromtxt(PHYS / "t21_1H_points.csv", delimiter=",", names=True)
    H = 0.1; cs = (-0.2, 0.0, 0.2)
    top, o, dx = grid_map([(a, b) for a in cs for b in cs], H / 2, H, ((-0.5, 0.9), (-0.45, 0.45)), H / 16)
    return terms_at(top, o, dx, H, np.column_stack([p["x"], p["y"]])), p["speed_pred"], p["speed_obs"]


def rot(wd):
    a = np.radians(wd); f = np.array([-np.sin(a), -np.cos(a)])        # the direction the wind blows towards
    return np.array([[f[0], f[1]], [-f[1], f[0]]])


def site_E():
    h = np.load(PHYS / "caseE_heights.npz"); o, dx = h["origin_xy"], float(h["dx"]); H = 5.7 / 250
    g, P, O = {k: [] for k in GEO_NAMES}, [], []
    for d, wd in zip("NESW", (0.0, 90.0, 180.0, 270.0)):
        p = np.genfromtxt(PHYS / f"caseE_{d}_points.csv", delimiter=",", names=True)
        xy = (np.column_stack([p["x_east"], p["y_north"]]) / 250) @ rot(wd).T
        t = terms_at(h[d], o, dx, H, xy)
        for k in GEO_NAMES: g[k].append(t[k])
        P.append(p["ratio_pred"]); O.append(p["ratio_obs"])
    return {k: np.concatenate(v) for k, v in g.items()}, np.concatenate(P), np.concatenate(O)


def build():
    parts = {"C": site_C(), "T": site_T(), "E": site_E()}
    ctx = {k: np.concatenate([parts[s][0][k] for s in SITES]) for k in GEO_NAMES}
    ctx["lp"] = np.concatenate([np.log(parts[s][1] / np.median(parts[s][1])) for s in SITES])
    site = np.concatenate([np.full(len(parts[s][1]), s) for s in SITES])
    ctx["src_T"] = (site == "T").astype(float); ctx["src_E"] = (site == "E").astype(float)
    r = np.round(np.concatenate([np.log(parts[s][1] / parts[s][2]) for s in SITES]), 2)   # grid 0.01
    return ctx, r, site


def folds(site):
    out = []
    for s in SITES:
        tr, te = np.where(site != s)[0], np.where(site == s)[0]
        out.append((f"leave out {s}", tr, te))
    return out


def pays(res, boot, keys):
    inc = res["guards"].get("inclusion_by_input", {}); p = res["guards"].get("null_bits_saved", {}).get("p", 1.0)
    ok = all(f["transfers"] for f in res["holdout"])
    return {k: {"inclusion": inc.get(k, 0), "bootstrap": boot.get(k, 0), "folds_ok": ok, "null_p": p,
                "pays": bool(inc.get(k, 0) >= 0.8 and boot.get(k, 0) >= 0.6 and ok and p <= 0.05)} for k in keys}


def lp_coef(res):
    return float(sum(c for t, c in zip(res["winner"]["terms"], res["winner"]["coef"]) if t == "contrast"))


def slope_by_band(mu, ctx, key="wall_cells", edges=(0, 2, 4, 8, 21)):
    """Descriptive: the contrast slope the fitted model implies within bands of `key` (OLS of mu on lp)."""
    out = {}
    for a, b in zip(edges[:-1], edges[1:]):
        m = (ctx[key] >= a) & (ctx[key] < b)
        if m.sum() >= 5: out[f"{a}-{b}"] = {"n": int(m.sum()), "slope": float(np.polyfit(ctx["lp"][m], mu[m], 1)[0])}
    return out


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--seeds", type=int, default=10); a = ap.parse_args()
    ctx, r, site = build(); n = len(r); fo = folds(site); lib = T.WIND + GEO + SRC
    syn = []
    for s in range(a.seeds):
        w = LF.search(lib, ctx, np.random.default_rng(1800 + s).normal(0, r.std(), n))["winner"]["terms"]
        syn.append([t for t in w if any(k in t for k in GEO_NAMES)])
    silent = sum(not f for f in syn)
    bctx = {k: v for k, v in ctx.items() if k not in GEO_NAMES}            # the grammar builds shapes from every ctx input
    base = LF.search(T.WIND + SRC, bctx, r, fo, full=True, name="contrast only")
    res = LF.search(lib, ctx, r, fo, full=True, name="contrast + geometry")
    boot = LF.boot_inputs(res, r); rule = pays(res, boot, GEO_NAMES)
    named = [k for k, v in rule.items() if v["pays"]]
    reading = "untrustworthy" if silent < 9 else ("named: " + ", ".join(named) if named else "not named")
    c0, c1 = lp_coef(base), lp_coef(res)
    explained = bool(named) and abs(c1) <= 0.5 * abs(c0)
    print("n", n, "silent", silent, "base", base["winner"]["terms"], "full", res["winner"]["terms"], reading,
          "lp coef", round(c0, 3), "->", round(c1, 3), flush=True)
    out = {"protocol": "physics/PROTOCOL-18.md", "n": n, "n_by_site": {s: int((site == s).sum()) for s in SITES},
           "synthetic": {"silent": silent, "runs": syn, "passed": silent >= 9},
           "contrast_only": LF._sum(base), "with_geometry": LF._sum(res), "rule": rule, "reading": reading,
           "lp_coef": {"without_geometry": c0, "with_geometry": c1, "explained_by_geometry": explained},
           "ctx": {k: v.tolist() for k, v in ctx.items()}, "site": site.tolist(), "r": r.tolist(), "mu": res["_mu"].tolist(),
           "implied_slope_by_wall_cells": {"contrast_only": slope_by_band(np.asarray(base["_mu"]), ctx), "with_geometry": slope_by_band(np.asarray(res["_mu"]), ctx)}}
    (PHYS / "contrast_fields.json").write_text(json.dumps(out, indent=1, default=float))


if __name__ == "__main__":
    main()

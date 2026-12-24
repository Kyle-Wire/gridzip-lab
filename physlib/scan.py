"""Protocol 37 upgrades to the physics compressor: model-agnostic passes over one residual table.

A table is y (n,), a dict of named input columns, and optionally group labels, coordinates and time order. Written
fresh for SPARC / gridzip-lab (numpy, scipy; scikit-learn only for `ceiling`). Every pass comes with its own null and
is tested on planted data in `physlib/test_scan.py` under the pass rules of physics/PROTOCOL-37.md.

  screen        U1 + U2  every input against the error: between-group and within-group nulls, family p, q
  interactions  U3       products and gates of the top inputs, largest-gain null, left-group-out gain
  structure     U4       what is left: per-group offset share, neighbour (Moran) and lag structure, permutation p
  symbolic      U5       depth-2 expressions, description-length cost, largest-gain null
  ceiling       U6       boosted trees left-group-out against a linear fit of the inputs
  shared        U7       one role measured in several tables, pooled with a signed combination
"""
from __future__ import annotations

import itertools
import math

import numpy as np
from scipy.stats import norm, rankdata

EPS = 1e-12


# ------------------------------------------------------------------------------------------------- helpers
def _codes(groups, n):
    if groups is None: return None, 0
    _, c = np.unique(np.asarray(groups).astype(str), return_inverse=True)
    return c, int(c.max()) + 1


def _gmean(v, c, G):
    """Group means of the columns of v (n, k) -> (G, k)."""
    s = np.zeros((G, v.shape[1])); np.add.at(s, c, v)
    return s / np.maximum(np.bincount(c, minlength=G), 1)[:, None]


def _z(v):
    v = v - v.mean(axis=0); return v / (np.sqrt((v ** 2).sum(axis=0)) + EPS)


def _within_perm(rng, c, G, order=None, shift=False):
    """A permutation of row indices that keeps every row inside its own group. shift=True rotates each group's rows
    (in `order`, e.g. time) by a random offset, which keeps the serial correlation the plain shuffle destroys."""
    n = len(c); idx = np.arange(n) if order is None else np.argsort(order, kind="stable")
    idx = idx[np.argsort(c[idx], kind="stable")]; out = np.empty(n, int)
    bounds = np.r_[0, np.cumsum(np.bincount(c, minlength=G))]
    for g in range(G):
        seg = idx[bounds[g]:bounds[g + 1]]
        if len(seg) == 0: continue
        out[seg] = np.roll(seg, rng.integers(1, max(len(seg), 2))) if shift else rng.permutation(seg)
    return out


def surrogate(rng, y, c=None, G=0, order=None, shift=False):
    """A null copy of y that keeps its clustering: group means dealt to other groups, deviations shuffled (or
    rotated) inside each group. With no groups: a plain shuffle (or one rotation)."""
    if c is None:
        return np.roll(y[np.argsort(order)] if order is not None else y, rng.integers(1, len(y))) if shift else rng.permutation(y)
    gm = _gmean(y[:, None], c, G)[:, 0]; dev = y - gm[c]
    return rng.permutation(gm)[c] + dev[_within_perm(rng, c, G, order, shift)]


def bh(p):
    """Benjamini-Hochberg q values."""
    p = np.asarray(p, float); m = len(p); o = np.argsort(p); q = np.empty(m)
    q[o] = np.minimum.accumulate((p[o] * m / np.arange(1, m + 1))[::-1])[::-1]
    return np.minimum(q, 1.0)


def _folds(c, G, n, k=5, seed=0):
    """Left-group-out folds (k of them); with no groups, k contiguous blocks."""
    if c is None: return np.arange(n) * k // n
    rng = np.random.default_rng(seed); lab = rng.permutation(G) % min(k, G)
    return lab[c]


def _oof(Xd, y, fold):
    """Out-of-fold least-squares prediction; Xd already has its intercept."""
    p = np.zeros(len(y))
    for f in np.unique(fold):
        te = fold == f; b = np.linalg.lstsq(Xd[~te], y[~te], rcond=None)[0]; p[te] = Xd[te] @ b
    return p


# ------------------------------------------------------------------------------------------- U1 + U2 screen
def screen(y, X, groups=None, n_perm=999, seed=0, order=None, shift=False, min_groups=6):
    """Signal table: every input against the error.

    between: rank correlation of group means, null by dealing the group means of y to other groups (n = groups).
    within:  rank correlation after taking each group's mean off both, null by shuffling y inside each group
             (shift=True: rotating in `order`, for serially correlated rows).
    row:     the old one-level row shuffle, kept for comparison only.
    p = 2 x min(p_between, p_within) capped at 1; fam_p from the largest statistic over all inputs at each level;
    q = Benjamini-Hochberg over p. With no groups everything is the row test.
    """
    y = np.asarray(y, float); n = len(y); names = list(X); rng = np.random.default_rng(seed)
    R = np.column_stack([rankdata(np.asarray(X[k], float)) for k in names]); ry = rankdata(y)
    c, G = _codes(groups, n); out = {}
    rz = _z(R); row_rho = rz.T @ _z(ry[:, None])[:, 0]
    null_row = np.empty((n_perm, len(names)))
    for i in range(n_perm): null_row[i] = rz.T @ _z(rng.permutation(ry)[:, None])[:, 0]
    p_row = (1 + (np.abs(null_row) >= np.abs(row_rho) - EPS).sum(0)) / (n_perm + 1)
    levels = {}
    if c is not None and 2 <= G < n:
        Rg = _gmean(R, c, G); yg = _gmean(ry[:, None], c, G)[:, 0]
        ym = _gmean(y[:, None], c, G)[:, 0]; demeaned = ym.var() <= 1e-6 * y.var()     # P56 W1: y is anomalies about its group mean
        if G >= min_groups and not demeaned:    # fewer groups, or nothing between groups to find: no between level
            live_b = Rg.std(0) > 1e-9; rgz = _z(np.column_stack([rankdata(Rg[:, j]) for j in range(Rg.shape[1])]))
            st = rgz.T @ _z(rankdata(yg)[:, None])[:, 0]; nl = np.empty((n_perm, len(names)))
            for i in range(n_perm): nl[i] = rgz.T @ _z(rankdata(rng.permutation(yg))[:, None])[:, 0]
            levels["between"] = (st, nl, live_b)
        Rw = R - Rg[c]; yw = ry - yg[c]; live_w = Rw.std(0) > 1e-9 * (R.std(0) + EPS)
        if live_w.any() and yw.std() > 0 and n > G + 3:
            rwz = _z(Rw); st = rwz.T @ _z(yw[:, None])[:, 0]; nl = np.empty((n_perm, len(names)))
            for i in range(n_perm): nl[i] = rwz.T @ _z(yw[_within_perm(rng, c, G, order, shift)][:, None])[:, 0]
            levels["within"] = (st, nl, live_w)
    if not levels:
        if shift:
            o = np.argsort(order) if order is not None else np.arange(n); null_row = np.empty((n_perm, len(names)))
            for i in range(n_perm):
                yy = np.empty(n); yy[o] = np.roll(ry[o], rng.integers(1, n)); null_row[i] = rz.T @ _z(yy[:, None])[:, 0]
        levels["row"] = (row_rho, null_row, R.std(0) > 0)
    P = np.ones((len(levels), len(names))); F = np.ones_like(P)
    for li, (lv, (st, nl, live)) in enumerate(levels.items()):
        a = np.abs(np.where(live, st, 0.0)); an = np.abs(np.where(live, nl, 0.0))
        P[li] = np.where(live, (1 + (an >= a - EPS).sum(0)) / (n_perm + 1), 1.0)
        mx = an.max(1); F[li] = np.where(live, (1 + (mx[:, None] >= a[None, :] - EPS).sum(0)) / (n_perm + 1), 1.0)
    mult = len(levels); p = np.minimum(1.0, mult * P.min(0)); fam = np.minimum(1.0, mult * F.min(0)); q = bh(p)
    for j, k in enumerate(names):
        r = {"rho_row": float(row_rho[j]), "p_row": float(p_row[j]), "p": float(p[j]), "fam_p": float(fam[j]), "q": float(q[j])}
        for li, (lv, (st, nl, live)) in enumerate(levels.items()):
            if lv != "row": r[f"rho_{lv}"] = float(st[j]) if live[j] else None; r[f"p_{lv}"] = float(P[li, j]) if live[j] else None
        best = int(np.argmin(P[:, j])); lv = list(levels)[best]
        r["level"] = lv; r["rho"] = float(levels[lv][0][j]) if levels[lv][2][j] else 0.0
        out[k] = r
    return {"n": n, "n_groups": G, "levels": list(levels), "n_perm": n_perm, "signals": out}


# ----------------------------------------------------------------------------------------- U3 interactions
def _resid(M, v):
    return v - M @ np.linalg.lstsq(M, v, rcond=None)[0]


def interactions(y, X, groups=None, top=6, n_perm=199, seed=0, rank_by=None, order=None, shift=False):
    """Products x_i * x_j and gates x_i * [x_j above its median] of the `top` inputs, each tested for what it adds
    to all main effects. Statistic: partial correlation with the main-effect residual. Null: the largest statistic
    over all candidates on clustered surrogates of that residual. Also the left-group-out gain in variance explained."""
    y = np.asarray(y, float); n = len(y); rng = np.random.default_rng(seed); c, G = _codes(groups, n)
    names = list(X)
    if rank_by is None:
        Z0 = _z(np.column_stack([rankdata(np.asarray(X[k], float)) for k in names]))
        rank_by = dict(zip(names, np.abs(Z0.T @ _z(rankdata(y)[:, None])[:, 0])))
    names = sorted(names, key=lambda k: -rank_by.get(k, 0))[:top]
    S = {}
    for k in names:
        v = np.asarray(X[k], float); sd = v.std()
        if sd > 0: S[k] = (v - v.mean()) / sd
    names = list(S)
    if len(names) < 2: return {"candidates": 0, "found": None, "table": []}
    M = np.column_stack([np.ones(n)] + [S[k] for k in names]); e = _resid(M, y)
    cand = {}
    for a, b in itertools.combinations(names, 2):
        cand[f"{a} x {b}"] = S[a] * S[b]
    for a, b in itertools.permutations(names, 2):
        if len(np.unique(S[b])) > 2: cand[f"{a} when {b} is high"] = S[a] * (S[b] > np.median(S[b]))
    C = np.column_stack([_resid(M, v) for v in cand.values()]); keep = C.std(0) > 1e-8
    keys = [k for k, ok in zip(cand, keep) if ok]; Cz = _z(C[:, keep])
    if not keys: return {"candidates": 0, "found": None, "table": []}
    st = Cz.T @ _z(e[:, None])[:, 0]; mx = np.empty(n_perm)
    for i in range(n_perm):
        es = _resid(M, surrogate(rng, e, c, G, order, shift)); mx[i] = np.abs(Cz.T @ _z(es[:, None])[:, 0]).max()
    fam = (1 + (mx[:, None] >= np.abs(st)[None, :] - EPS).sum(0)) / (n_perm + 1)
    fold = _folds(c, G, n, seed=seed); base = _oof(M, y, fold); v0 = ((y - base) ** 2).sum()
    tab = []
    for j in np.argsort(-np.abs(st))[:8]:
        p1 = _oof(np.column_stack([M, cand[keys[j]]]), y, fold)
        tab.append({"term": keys[j], "partial_r": float(st[j]), "fam_p": float(fam[j]),
                    "oof_gain": float(1 - ((y - p1) ** 2).sum() / v0)})
    best = tab[0]; found = best if (best["fam_p"] < 0.05 and best["oof_gain"] > 0) else None
    return {"candidates": len(keys), "inputs": names, "found": found, "table": tab}


# -------------------------------------------------------------------------------------------- U4 structure
def _knn(coords, k):
    from scipy.spatial import cKDTree
    k = min(k, len(coords) - 1); t = cKDTree(coords); _, ix = t.query(coords, k=k + 1)
    return ix[:, 1:]


def structure(e, coords=None, time=None, groups=None, k=8, n_perm=499, seed=0):
    """What is left in a residual: the share that is a per-group offset (with a shuffle p), neighbour structure
    (Moran's I over k nearest neighbours, computed on the residual with group means taken off when groups are given,
    null by shuffling inside groups), and lag-1 correlation in time order inside each group (null the same way)."""
    e = np.asarray(e, float); n = len(e); rng = np.random.default_rng(seed); c, G = _codes(groups, n); out = {"n": n}
    w = e - e.mean()
    if c is not None and 1 < G < n:
        gm = _gmean(e[:, None], c, G)[:, 0]; cnt = np.bincount(c, minlength=G)
        def icc(v):
            m = _gmean(v[:, None], c, G)[:, 0]; ssb = (cnt * (m - v.mean()) ** 2).sum(); ssw = ((v - m[c]) ** 2).sum()
            msb = ssb / (G - 1); msw = ssw / max(n - G, 1); n0 = (n - (cnt ** 2).sum() / n) / (G - 1)
            return (msb - msw) / (msb + (n0 - 1) * msw + EPS)
        s = icc(e); nl = np.array([icc(rng.permutation(e)) for _ in range(n_perm)])
        out["group_share"] = {"icc": float(max(s, 0.0)), "p": float((1 + (nl >= s).sum()) / (n_perm + 1)), "n_groups": G,
                              "offsets": {str(g): float(v) for g, v in zip(np.unique(np.asarray(groups).astype(str)), gm)}}
        w = e - gm[c]
    perm = (lambda: w[_within_perm(rng, c, G)]) if c is not None else (lambda: rng.permutation(w))
    if coords is not None and n > k + 2:
        ix = _knn(np.asarray(coords, float), k); den = (w ** 2).sum() + EPS
        I = lambda v: float((v[:, None] * v[ix]).sum() / ix.shape[1] / ((v ** 2).sum() + EPS))
        s = I(w); nl = np.array([I(perm()) for _ in range(n_perm)])
        out["neighbour"] = {"moran_I": s, "p": float((1 + (nl >= s).sum()) / (n_perm + 1)), "k": int(ix.shape[1]),
                            "null_95": float(np.quantile(nl, 0.95))}
    if time is not None and n > 8:
        t = np.asarray(time, float); o = np.lexsort((t, c)) if c is not None else np.argsort(t)
        same = np.ones(n - 1, bool) if c is None else (c[o][1:] == c[o][:-1])
        def lag(v):
            a, b = v[o][1:][same], v[o][:-1][same]
            return float((a * b).sum() / (np.sqrt((a ** 2).sum() * (b ** 2).sum()) + EPS))
        s = lag(w); nl = np.array([lag(perm()) for _ in range(n_perm)])
        out["lag"] = {"r1": s, "p": float((1 + (nl >= s).sum()) / (n_perm + 1)), "pairs": int(same.sum()),
                      "null_95": float(np.quantile(nl, 0.95))}
    return out


# --------------------------------------------------------------------------------------------- U5 symbolic
_UN = {"x": lambda v: v, "log x": lambda v: np.log(np.abs(v) + 1e-9), "sqrt x": lambda v: np.sqrt(np.abs(v)),
       "x^2": lambda v: v * v, "1/x": lambda v: 1.0 / np.where(np.abs(v) < 1e-9, np.nan, v)}


def _expressions(X, max_inputs=10, rank_by=None):
    names = list(X)
    if rank_by is not None: names = sorted(names, key=lambda k: -rank_by.get(k, 0))
    names = names[:max_inputs]; V = {k: np.asarray(X[k], float) for k in names}; d1, d2 = {}, {}
    for k, v in V.items():
        pos = np.all(v > 0)
        for u, f in _UN.items():
            if u in ("log x", "sqrt x", "1/x") and not pos: continue
            d1[(u.replace("x", k) if u != "x" else k, (k,), u)] = f(v)
        if len(np.unique(v)) > 4:
            for qn in (0.25, 0.5, 0.75):
                d1[(f"{k} above its {int(qn * 100)}th pct", (k,), "step")] = (v > np.quantile(v, qn)).astype(float)
    for a, b in itertools.combinations(names, 2):
        d2[(f"{a} * {b}", (a, b), "product")] = V[a] * V[b]
        for p, q in ((a, b), (b, a)):
            if np.all(np.abs(V[q]) > 1e-9) and np.all(V[q] > 0): d2[(f"{p} / {q}", (p, q), "ratio")] = V[p] / V[q]
    def clean(d):
        out = {}
        for key, v in d.items():
            if np.all(np.isfinite(v)) and v.std() > 1e-12 * (abs(v.mean()) + 1): out[key] = v
        return out
    return clean(d1), clean(d2)


def symbolic(y, X, groups=None, n_perm=99, seed=0, max_inputs=10, order=None, shift=False):
    """One-expression symbolic regression: y ~ a + b * f. Depth 1: x, log, sqrt, square, inverse, step at a quartile.
    Depth 2: products and ratios of two inputs. Cost of naming an expression = log2(size of its depth's set) + its
    depth in bits, so a deeper form must pay for itself; gain = bits saved against the intercept-only code.
    Null: the largest gain over all expressions on clustered surrogates of y. Also the left-group-out gain."""
    y = np.asarray(y, float); n = len(y); rng = np.random.default_rng(seed); c, G = _codes(groups, n)
    Z0 = {k: abs(float(np.corrcoef(rankdata(np.asarray(X[k], float)), rankdata(y))[0, 1])) if np.std(X[k]) > 0 else 0.0 for k in X}
    d1, d2 = _expressions(X, max_inputs, Z0); keys = list(d1) + list(d2)
    if not keys: return {"candidates": 0, "found": None, "table": []}
    cost = np.array([math.log2(len(d1)) + 1] * len(d1) + [math.log2(max(len(d2), 1)) + 2] * len(d2))
    Fz = _z(np.column_stack([np.nan_to_num(v) for v in list(d1.values()) + list(d2.values())]))
    def gains(v):
        r = Fz.T @ _z(v[:, None])[:, 0]
        return -0.5 * n * np.log2(np.maximum(1 - r ** 2, 1e-12)) - cost - 0.5 * math.log2(n), r
    g, r = gains(y); mx = np.array([gains(surrogate(rng, y, c, G, order, shift))[0].max() for _ in range(n_perm)])
    fam = (1 + (mx[:, None] >= g[None, :] - EPS).sum(0)) / (n_perm + 1)
    fold = _folds(c, G, n, seed=seed); v0 = ((y - _oof(np.ones((n, 1)), y, fold)) ** 2).sum(); tab = []
    allv = list(d1.values()) + list(d2.values())
    for j in np.argsort(-g)[:8]:
        p1 = _oof(np.column_stack([np.ones(n), allv[j]]), y, fold)
        tab.append({"expr": keys[j][0], "inputs": list(keys[j][1]), "form": keys[j][2], "r": float(r[j]),
                    "bits_saved": float(g[j]), "bits_per_reading": float(g[j] / n), "fam_p": float(fam[j]),
                    "oof_gain": float(1 - ((y - p1) ** 2).sum() / v0)})
    best = tab[0]; found = best if (best["bits_saved"] > 0 and best["fam_p"] < 0.05 and best["oof_gain"] > 0) else None
    return {"candidates": len(keys), "depth1": len(d1), "depth2": len(d2), "found": found, "table": tab,
            "null_max_bits_95": float(np.quantile(mx, 0.95))}


# ---------------------------------------------------------------------------------------------- U6 ceiling
def ceiling(y, X, groups=None, seed=0, max_rows=20000, k=5):
    """How much of the error any smooth function of the inputs could explain, left-group-out: boosted trees against
    a plain linear fit of the same inputs. A large gap = structure the linear library cannot say; both near zero =
    the inputs do not carry the error (look for new inputs, not new formulas)."""
    from sklearn.ensemble import HistGradientBoostingRegressor
    y = np.asarray(y, float); n = len(y); rng = np.random.default_rng(seed)
    M = np.column_stack([np.asarray(X[k_], float) for k_ in X]); c, G = _codes(groups, n)
    if n > max_rows:
        s = np.sort(rng.choice(n, max_rows, replace=False)); y, M = y[s], M[s]; c = c[s] if c is not None else None; n = max_rows
        if c is not None: _, c = np.unique(c, return_inverse=True); G = int(c.max()) + 1
    fold = _folds(c, G, n, k=k, seed=seed); pg = np.zeros(n); pl = np.zeros(n); p0 = np.zeros(n)
    Ms = (M - M.mean(0)) / (M.std(0) + EPS); Xd = np.column_stack([np.ones(n), Ms])
    for f in np.unique(fold):
        te = fold == f; p0[te] = y[~te].mean()
        m = HistGradientBoostingRegressor(max_iter=150, max_depth=3, learning_rate=0.06, min_samples_leaf=max(5, int(0.02 * (~te).sum())),
                                          l2_regularization=1.0, random_state=seed)
        pg[te] = m.fit(M[~te], y[~te]).predict(M[te])
        A = Xd[~te]; b = np.linalg.solve(A.T @ A + 1e-3 * len(A) * np.eye(A.shape[1]), A.T @ y[~te]); pl[te] = Xd[te] @ b
    v0 = ((y - p0) ** 2).sum() + EPS
    r2g = float(1 - ((y - pg) ** 2).sum() / v0); r2l = float(1 - ((y - pl) ** 2).sum() / v0)
    return {"n": n, "trees_oof_r2": r2g, "linear_oof_r2": r2l, "gap": r2g - max(r2l, 0.0), "grouped": c is not None}


# ----------------------------------------------------------------------------------------------- U7 shared
def role_z(y, x, groups=None, n_perm=999, seed=0, order=None, shift=False):
    """Signed z of one role in one table, from the two-level screen p."""
    s = screen(y, {"role": x}, groups, n_perm=n_perm, seed=seed, order=order, shift=shift)["signals"]["role"]
    p = min(max(s["p"], 1.0 / (n_perm + 1)), 1.0)
    return {"z": float(np.sign(s["rho"]) * norm.isf(p / 2)), "rho": s["rho"], "p": p, "level": s["level"]}


def shared(zs):
    """Stouffer's signed combination of one role's z across tables: {table: z} -> pooled z, two-sided p, and how many
    tables agree in sign. A role that is weak everywhere but always the same way shows up here."""
    names = list(zs); z = np.array([zs[k] for k in names], float); m = len(z)
    if m == 0: return {"m": 0, "z": 0.0, "p": 1.0}
    Z = float(z.sum() / math.sqrt(m)); pos = int((z > 0).sum())
    return {"m": m, "z": Z, "p": float(2 * norm.sf(abs(Z))), "same_sign": max(pos, m - pos), "tables": dict(zip(names, map(float, z)))}

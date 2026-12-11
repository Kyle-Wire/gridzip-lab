"""Protocol 38 upgrades: from "what does the error follow" to "what would a fix buy, and is it a cause".

Written fresh for SPARC / gridzip-lab (numpy, scipy; scikit-learn only for `importance`). Each pass is tested on
planted data in `physlib/test_causal.py` under the pass rules of physics/PROTOCOL-38C.md.

  gain_forecast   V1  drop in typical miss if a named term were fixed, groups left out, interval by group resampling
  bma             V2  random-intercept Bayesian model averaging: posterior inclusion probability and effect per input
  graph           V3  which inputs stay tied to the error when the others are held fixed (PC-style, group-aware)
  leak_check      V3  inputs that are functions of the measurement
  importance      V4  left-group-out permutation importance and effect curve on boosted trees
  contrast        V5  "too flat / too stretched" with measurement scatter allowed for
  mde             V6  smallest rank correlation a table could find
  delta_screen    V7  paired before/after errors: where does a fix help
"""
from __future__ import annotations

import itertools
import math

import numpy as np
from scipy.stats import norm, rankdata

from . import scan

EPS = 1e-12


def _typ(v):
    """Typical miss: median |v|, or the mean |v| when more than half the readings are exact (median 0)."""
    a = np.abs(np.asarray(v, float)); m = float(np.median(a)); return m if m > 0 else float(a.mean())


def _boot_groups(rng, c, G, n):
    """Row indices of one resample of whole groups (rows when there are no groups)."""
    if c is None: return rng.integers(0, n, n)
    pick = rng.integers(0, G, G); order = np.argsort(c, kind="stable"); b = np.r_[0, np.cumsum(np.bincount(c, minlength=G))]
    return np.concatenate([order[b[g]:b[g + 1]] for g in pick])


# ------------------------------------------------------------------------------------------- V8 spatial tiles
def blocked(y, X, groups, coords, per_group=16):
    """Tile table for rows that are neighbors in space (A7): each group is cut into about per_group tiles
    (equal-count strips along x, then equal-count cuts along y inside each strip) and the error and every input are
    averaged per tile. Returns (y_tile, X_tile, group_of_tile, raster_order, rows_per_tile); feed these to scan.screen,
    shape_screen, bma or graph with order=raster_order, shift=True (A8): tiles are rotated, not shuffled, so
    neighboring tiles stay neighbors."""
    y = np.asarray(y, float); n = len(y); c, G = scan._codes(groups, n)
    if c is None: c, G = np.zeros(n, int), 1
    xy = np.asarray(coords, float); k = max(2, int(round(math.sqrt(per_group)))); tile = np.zeros(n, int); nt = 0
    for g in range(G):
        idx = np.flatnonzero(c == g)
        if len(idx) < 2 * k * k: tile[idx] = nt; nt += 1; continue
        sx = np.minimum(k - 1, (np.argsort(np.argsort(xy[idx, 0], kind="stable")) * k) // len(idx))
        for a in range(k):
            sub = idx[sx == a]; sy = np.minimum(k - 1, (np.argsort(np.argsort(xy[sub, 1], kind="stable")) * k) // max(len(sub), 1))
            tile[sub] = nt + a * k + sy
        nt += k * k
    u, inv = np.unique(tile, return_inverse=True); cnt = np.bincount(inv).astype(float); m = lambda v: np.bincount(inv, weights=np.asarray(v, float)) / cnt
    gt = np.zeros(len(u), int); gt[inv] = c
    return m(y), {a: m(v) for a, v in X.items()}, gt, u.astype(float), cnt

# ------------------------------------------------------------------------------------------- V4b curved-effect read
def _edges(x, k):
    """Inner bin edges for up to k equal-count bins (the distinct values themselves when there are k or fewer)."""
    u = np.unique(x)
    if len(u) <= k: return (u[:-1] + u[1:]) / 2
    return np.unique(np.quantile(x, np.arange(1, k) / k))


def _eta(B, cnt, V):
    """Share of the spread of each row of V (already centred) that sits between bins. B: one-hot rows x bins."""
    m = (V @ B) / np.maximum(cnt, 1); return (m * m * cnt).sum(-1) / ((V * V).sum(-1) + EPS)


def shape_screen(y, X, groups=None, k=5, n_perm=199, seed=0, max_rows=20000, min_groups=8, order=None, shift=False):
    """Which input carries an effect of ANY shape (step, U, threshold), with a group-aware chance check (A6).

    Per input, the error's spread between equal-count bins of the input (eta squared), at two levels: between
    groups (group means, bins = min(k, G // 4)) and within groups (the error's deviation from its group mean, binned
    on the raw input; null = shuffle within group, or rotate with order/shift for serial data). Every statistic is
    standardized against its own shuffles; the family p uses the max over all inputs and levels, with the same
    shuffle of the error for every input. No model is fitted."""
    y = np.asarray(y, float); n = len(y); rng = np.random.default_rng(seed); c, G = scan._codes(groups, n)
    X = {a: np.asarray(v, float) for a, v in X.items()}
    if n > max_rows:
        i = np.sort(rng.choice(n, max_rows, replace=False)); y = y[i]; X = {a: v[i] for a, v in X.items()}
        order = None if order is None else np.asarray(order)[i]
        if c is not None: c, G = scan._codes(c[i], len(i))
        n = len(y)
    tests = []                                                              # (name, level, B, cnt)
    def onehot(v, kk):
        ed = _edges(v, kk); b = np.searchsorted(ed, v, side="right"); B = np.eye(len(ed) + 1)[b]; return B, B.sum(0)
    if c is None:
        V0 = y - y.mean(); perm = lambda: rng.permutation(n)
        for a, v in X.items():
            if np.ptp(v) > EPS: tests.append((a, "rows", *onehot(v, k)))
        obs = {(a, lv): float(_eta(B, cnt, V0[None])[0]) for a, lv, B, cnt in tests}
        null = np.array([[ _eta(B, cnt, V0[i][None])[0] for a, lv, B, cnt in tests] for i in (perm() for _ in range(n_perm))])
    else:
        gy = scan._gmean(y[:, None], c, G)[:, 0]; ge = gy - gy.mean(); de = y - gy[c]
        tb, tw = [], []
        for a, v in X.items():
            gv = scan._gmean(v[:, None], c, G)[:, 0]
            if G >= min_groups and np.ptp(gv) > EPS and min(k, G // 4) >= 2: tb.append((a, "between", *onehot(gv, min(k, G // 4))))
            if n - G >= 8 and (v - gv[c]).std() > EPS: tw.append((a, "within", *onehot(v, k)))
        tests = tb + tw
        obs = {(a, lv): float(_eta(B, cnt, (ge if lv == "between" else de)[None])[0]) for a, lv, B, cnt in tests}
        null = np.empty((n_perm, len(tests)))
        for i in range(n_perm):
            pg = ge[rng.permutation(G)]; pw = de[scan._within_perm(rng, c, G, order, shift)]
            null[i] = [_eta(B, cnt, (pg if lv == "between" else pw)[None])[0] for a, lv, B, cnt in tests]
    out = {}
    if not tests: return dict(inputs={}, n_tests=0)
    o = np.array([obs[(a, lv)] for a, lv, *_ in tests]); mu = null.mean(0); sd = null.std(0) + EPS
    z = (o - mu) / sd; zn = (null - mu) / sd; zmax = zn.max(1)
    p = (1 + (null >= o - 1e-12).sum(0)) / (n_perm + 1)
    for a in X:
        idx = [j for j, t in enumerate(tests) if t[0] == a]
        if not idx: continue
        j = min(idx, key=lambda q: p[q]); v = X[a]
        if c is not None and tests[j][1] == "between": xv = scan._gmean(v[:, None], c, G)[:, 0]; yv = gy
        else: xv, yv = v, y
        ed = _edges(xv, tests[j][2].shape[1]); b = np.searchsorted(ed, xv, side="right"); kk = len(ed) + 1; cnt = np.bincount(b, minlength=kk)
        curve = [dict(x=float(xv[b == q].mean()), y=float(yv[b == q].mean() - yv.mean()), n=int(cnt[q])) for q in range(kk) if cnt[q]]
        out[a] = dict(eta=float(o[j]), z=float(z[j]), p=float(min(1.0, len(idx) * p[j])), level=tests[j][1],
                      fam_p=float((1 + (zmax >= max(z[q] for q in idx) - 1e-12).sum()) / (n_perm + 1)), curve=curve)
    return dict(inputs=dict(sorted(out.items(), key=lambda t: (t[1]["fam_p"], -t[1]["z"]))), n_tests=len(tests), n=int(n), groups=int(G or 0))


# ------------------------------------------------------------------------------------------- V1 expected gain
def gain_forecast(y, x, groups=None, cap=None, bar=None, subset=None, n_boot=400, seed=0, bins=None):
    """Forecast of the drop in typical miss (median |y|) if the term in x were fixed.

    cap=None: the fix removes the fitted straight-line part b (x - mean x), with b fitted on the other groups.
    bins=k:   the fix removes the binned mean of y over k equal-count bins of x (any shape, A6), fitted on the
              other groups.
    cap=c:    the fix can only remove c * max(x, 0) (a physical limit, e.g. a carve can lower the water by at most
              the depth it adds); nothing is fitted.
    subset: boolean rows the forecast is for (e.g. the probe sites). Interval: 10th to 90th percentile over
    resampled groups. p_bar: share of resamples whose gain reaches `bar`."""
    y = np.asarray(y, float); x = np.asarray(x, float); n = len(y); c, G = scan._codes(groups, n)
    _typ = (lambda v: float(np.median(np.abs(v)))) if np.median(np.abs(y)) > 0 else (lambda v: float(np.mean(np.abs(v))))      # one yardstick before and after
    sub = np.ones(n, bool) if subset is None else np.asarray(subset, bool); rng = np.random.default_rng(seed)

    def removed(tr, te):
        if cap is not None: return cap * np.clip(x[te], 0, None)
        if bins:
            ed = _edges(x[tr], bins); bt = np.searchsorted(ed, x[tr], side="right"); k = len(ed) + 1; ym = y[tr].mean()
            cnt = np.bincount(bt, minlength=k); mu = np.bincount(bt, weights=y[tr] - ym, minlength=k) / np.maximum(cnt, 1)
            return mu[np.searchsorted(ed, x[te], side="right")]
        xm = x[tr].mean(); b = ((x[tr] - xm) * (y[tr] - y[tr].mean())).sum() / (((x[tr] - xm) ** 2).sum() + EPS)
        return b * (x[te] - xm)

    new = y.copy()
    if cap is not None or c is None or G < 3: new = y - removed(np.arange(n), np.arange(n))
    else:
        for g in range(G):
            te = c == g; new[te] = y[te] - removed(~te, te)
    gain = _typ(y[sub]) - _typ(new[sub]); boots = []
    for _ in range(n_boot):
        i = _boot_groups(rng, c, G, n)
        if cap is None and np.ptp(x[i]) < EPS: continue
        r = removed(i, i); s = sub[i]
        if s.sum() < 2: continue
        boots.append(_typ(y[i][s]) - _typ((y[i] - r)[s]))
    boots = np.array(boots) if boots else np.array([gain])
    lo, hi = np.quantile(boots, [0.10, 0.90])
    return dict(gain=float(gain), lo=float(min(lo, gain)), hi=float(max(hi, gain)), typical=_typ(y[sub]),
                share=float(gain / (_typ(y[sub]) + EPS)), p_bar=None if bar is None else float((boots >= bar).mean()),
                mode="cap" if cap is not None else "bins" if bins else "fitted", n_boot=int(len(boots)))


# ------------------------------------------------------------------------------------- V2 Bayesian inclusion
def _vc(r, c, G, ng):
    """Variance parts (within, between) of a residual by one-way moments."""
    n = len(r); gm = np.bincount(c, weights=r, minlength=G) / ng
    sw = ((r - gm[c]) ** 2).sum() / max(n - G, 1); n0 = (n - (ng ** 2).sum() / n) / max(G - 1, 1)
    return max(sw, EPS), max((((gm - r.mean()) ** 2 * ng).sum() / max(G - 1, 1) - sw) / max(n0, EPS), 0.0)


def _fit_ri(y, A, c, G, ng, gy, gA):
    """Random-intercept fit of y on A (intercept included) with the variance parts re-estimated for THIS model
    (two passes), so a real between-group input is not charged for the group variance it explains. Returns
    coefficients, their variances, and minus twice the marginal log-likelihood."""
    n = len(y)
    if c is None:
        beta, *_ = np.linalg.lstsq(A, y, rcond=None); rss = float(((y - A @ beta) ** 2).sum()); s2 = rss / n
        return beta, np.diag(np.linalg.pinv(A.T @ A)) * rss / max(n - A.shape[1], 1), n * math.log(max(s2, EPS)) + n
    beta, *_ = np.linalg.lstsq(A, y, rcond=None)
    for _ in range(2):
        sw, sb = _vc(y - A @ beta, c, G, ng); th = (1 - np.sqrt(sw / (sw + ng * sb)))[c]
        yt = y - th * gy[c]; At = A - th[:, None] * gA[c]; beta, *_ = np.linalg.lstsq(At, yt, rcond=None)
    rss = float(((yt - At @ beta) ** 2).sum())
    m2ll = np.log(sw + ng * sb).sum() + (n - G) * math.log(sw) + rss / sw
    return beta, np.diag(np.linalg.pinv(At.T @ At)) * sw, float(m2ll)


def bma(y, X, groups=None, max_size=3, top=12, prior=None, order=None):
    """Posterior inclusion probability (PIP) of each input in a random-intercept linear model of the error, by
    averaging every subset of up to `max_size` of the `top` inputs with BIC weights on the marginal likelihood
    (variance parts refitted per subset). prior: chance an input belongs (default 1/number of inputs, capped at
    0.25). order: row order for serially correlated tables; the lag-1 correlation of the null residual then shrinks
    the evidence. The BIC sample size is the effective one, n / (1 + (rows per group - 1) ICC). Effects are in y
    units per one SD of input."""
    names = list(X); y = np.asarray(y, float); n = len(y); c, G = scan._codes(groups, n)
    M = np.column_stack([np.asarray(X[k], float) for k in names]); sd = M.std(axis=0); keep = sd > EPS
    names = [k for k, ok in zip(names, keep) if ok]; M = (M[:, keep] - M[:, keep].mean(axis=0)) / sd[keep]; p = len(names)
    if p == 0 or (G if c is not None else n) < 12:      # smallest design tested on planted data: 12 groups
        return dict(pip={}, effect={}, icc=0.0, n_eff=n, models=0, best=[], skipped="fewer than 12 independent units")
    ones = np.ones((n, 1)); ng = None if c is None else np.bincount(c, minlength=G).astype(float)
    gy = None if c is None else scan._gmean(y[:, None], c, G)[:, 0]; gM = None if c is None else scan._gmean(M, c, G)
    r0 = y - y.mean(); icc = 0.0; shrink = 1.0
    if c is not None: sw, sb = _vc(r0, c, G, ng); icc = sb / (sb + sw)
    if order is not None:
        o = np.argsort(order, kind="stable"); o = o[np.argsort(c[o], kind="stable")] if c is not None else o
        d = r0 - (gy[c] - y.mean() if c is not None else 0); a, b = d[o][:-1], d[o][1:]; same = np.ones(n - 1, bool) if c is None else c[o][:-1] == c[o][1:]
        r1 = float(np.clip((a[same] * b[same]).sum() / ((d ** 2).sum() + EPS), 0, 0.99)); shrink = (1 - r1) / (1 + r1)
    n_eff = n * shrink / (1 + (n / max(G, 1) - 1) * icc) if c is not None else n * shrink
    corr = np.abs(scan._z(M).T @ scan._z(r0[:, None])[:, 0])
    if c is not None: corr = np.maximum(corr, np.abs(scan._z(gM).T @ scan._z((gy - gy.mean())[:, None])[:, 0]) * (gM.std(0) > EPS))
    cand = list(np.argsort(-corr)[:top]); pi = prior if prior is not None else min(0.25, 1.0 / p); rows = []
    gA_all = None if c is None else np.column_stack([np.ones(G), gM])
    for k in range(0, max_size + 1):
        for S in itertools.combinations(cand, k):
            A = np.column_stack([ones] + [M[:, j] for j in S]); gA = None if c is None else gA_all[:, [0] + [j + 1 for j in S]]
            beta, var, m2ll = _fit_ri(y, A, c, G, ng, gy, gA)
            bic = shrink * m2ll + k * math.log(max(n_eff, 2.0))
            rows.append((S, -0.5 * bic + k * math.log(pi) + (p - k) * math.log(1 - pi), beta[1:], var[1:] / shrink, m2ll))
    lw = np.array([r[1] for r in rows]); w = np.exp(lw - lw.max()); w /= w.sum()
    pip = np.zeros(p); m1 = np.zeros(p); m2 = np.zeros(p)
    for (S, _, b, v, _m), wi in zip(rows, w):
        for j, bj, vj in zip(S, b, v): pip[j] += wi; m1[j] += wi * bj; m2[j] += wi * (vj + bj ** 2)
    eff = {}
    for j in range(p):
        if pip[j] > 1e-6:
            mu = m1[j] / pip[j]; s = math.sqrt(max(m2[j] / pip[j] - mu ** 2, 0)); eff[names[j]] = (float(mu), float(mu - 1.645 * s), float(mu + 1.645 * s))
    best = rows[int(np.argmax(lw))][0]
    return dict(pip={names[j]: float(pip[j]) for j in range(p)}, effect=eff, icc=float(icc), n_eff=float(n_eff), models=len(rows), best=[names[j] for j in best])


# ------------------------------------------------------------------------------------------- V3 cause graph
def _resid(v, Z):
    if Z is None or Z.shape[1] == 0: return v - v.mean()
    A = np.column_stack([np.ones(len(v)), Z]); return v - A @ np.linalg.lstsq(A, v, rcond=None)[0]


def _assoc_p(rx, re, c, G, rng, n_perm, min_groups=6):
    """Group-aware p for an association between two residual columns: between-group and within-group permutation
    tests, p = twice the smaller (as scan.screen). Plain permutation with no groups."""
    def cor(a, b):
        a = a - a.mean(axis=-1, keepdims=True); b = b - b.mean(axis=-1, keepdims=True)
        return (a * b).sum(axis=-1) / (np.sqrt((a ** 2).sum(axis=-1) * (b ** 2).sum(axis=-1)) + EPS)
    if c is None:
        obs = abs(cor(rx, re)); null = np.array([abs(cor(rx, rng.permutation(re))) for _ in range(n_perm)])
        return float((1 + (null >= obs - 1e-12).sum()) / (n_perm + 1)), float(cor(rx, re))
    ps = []; gx = scan._gmean(rx[:, None], c, G)[:, 0]; ge = scan._gmean(re[:, None], c, G)[:, 0]
    if G >= min_groups and gx.std() > EPS:
        obs = abs(cor(gx, ge)); null = np.abs(cor(gx[None, :], np.array([rng.permutation(ge) for _ in range(n_perm)])))
        ps.append((1 + (null >= obs - 1e-12).sum()) / (n_perm + 1))
    dx = rx - gx[c]; de = re - ge[c]
    if len(rx) - G >= 8 and dx.std() > EPS and de.std() > EPS:
        obs = abs(cor(dx, de)); null = np.array([abs(cor(dx, de[scan._within_perm(rng, c, G)])) for _ in range(n_perm)])
        ps.append((1 + (null >= obs - 1e-12).sum()) / (n_perm + 1))
    if not ps: return 1.0, float(cor(rx, re))
    return float(min(1.0, len(ps) * min(ps))), float(cor(rx, re))


def graph(y, X, groups=None, max_cond=2, top=8, alpha=0.05, n_perm=199, max_rows=12000, seed=0, order=None, shift=False):
    """Which inputs stay tied to the error when the other inputs are held fixed. PC-style: an input is "direct"
    if it passes the family-wide marginal test (scan.screen fam_p <= alpha) and no set of up to `max_cond` other
    surviving inputs screens it off (conditional p > alpha). Ranks are used throughout. Returns per input:
    marginal p, direct, screened_by. Direct means "not explained by another listed input", not proven cause."""
    names = [k for k in X if np.nanstd(np.asarray(X[k], float)) > EPS]; y = np.asarray(y, float); n = len(y)
    rng = np.random.default_rng(seed); c, G = scan._codes(groups, n); idx = np.arange(n)
    if n > max_rows:
        if c is None: idx = np.sort(rng.choice(n, max_rows, replace=False))
        else:
            gs = rng.permutation(G); cnt = np.bincount(c, minlength=G); keep = gs[np.cumsum(cnt[gs]) <= max_rows]
            idx = np.flatnonzero(np.isin(c, keep if len(keep) >= 2 else gs[:2]))
        y = y[idx]; c, G = scan._codes(None if groups is None else np.asarray(groups)[idx], len(idx))
    R = {k: rankdata(np.asarray(X[k], float)[idx]) for k in names}; e = rankdata(y)
    sc = scan.screen(y, {k: np.asarray(X[k], float)[idx] for k in names}, None if c is None else c, n_perm=999, seed=seed,
                     order=None if order is None else np.asarray(order)[idx], shift=shift)["signals"]
    marg = {k: (sc[k]["fam_p"], sc[k]["rho"]) for k in names}
    alive = sorted([k for k in names if marg[k][0] <= alpha], key=lambda k: marg[k][0])[:top]
    out = {k: dict(p=marg[k][0], rho=marg[k][1], direct=False, screened_by=None) for k in names}
    for k in alive: out[k]["direct"] = True
    for size in range(1, max_cond + 1):
        for k in list(alive):
            others = [o for o in alive if o != k]
            for S in itertools.combinations(others, size):
                Z = np.column_stack([R[s] for s in S])
                p, _ = _assoc_p(_resid(R[k], Z), _resid(e, Z), c, G, rng, n_perm)
                if p > alpha:
                    out[k].update(direct=False, screened_by=list(S), p_given=float(p)); alive.remove(k); break
    return dict(inputs=out, direct=[k for k in names if out[k]["direct"]], tested=len(names), rows=int(len(idx)))


def leak_check(X, y, pred=None, obs=None, thr=0.97):
    """Flag inputs that are (nearly) a function of the measurement or of the error itself: |rank correlation|
    above `thr` with y, with obs, or R2 above thr of a quadratic fit on (y, pred) when pred is known."""
    y = np.asarray(y, float); out = {}
    if obs is None and pred is not None: obs = np.asarray(pred, float) - y
    for k, v in X.items():
        v = np.asarray(v, float)
        if v.std() < EPS: out[k] = dict(leak=False, score=0.0); continue
        rv = rankdata(v); s = [abs(np.corrcoef(rv, rankdata(y))[0, 1])]
        if obs is not None: s.append(abs(np.corrcoef(rv, rankdata(obs))[0, 1]))
        if pred is not None:
            p = np.asarray(pred, float); A = np.column_stack([np.ones(len(y)), y, p, y * p, y ** 2, p ** 2])
            if abs(np.corrcoef(rv, rankdata(p))[0, 1]) < thr:      # an input that IS the model output is not a leak
                r = v - A @ np.linalg.lstsq(A, v, rcond=None)[0]; s.append(1 - r.var() / v.var())
        out[k] = dict(leak=bool(max(s) > thr), score=float(max(s)))
    return out


# -------------------------------------------------------------------------------- V4 importance and shape
def importance(y, X, groups=None, k=5, max_rows=20000, repeats=2, curve_top=3, seed=0, n_null=19):
    """Left-group-out permutation importance on boosted trees: the share of error variance lost when one input is
    scrambled in the held-out groups. Also a binned effect curve for the top inputs (model prediction as that input
    moves through its deciles, others as observed). Importances count only when the left-group-out R2 beats every one
    of `n_null` group-keeping surrogate copies of y (p <= 0.05 at 19); otherwise `above_chance` is False and top is None."""
    from sklearn.ensemble import HistGradientBoostingRegressor
    names = list(X); y = np.asarray(y, float); n = len(y); rng = np.random.default_rng(seed)
    M = np.column_stack([np.asarray(X[q], float) for q in names]); g = None if groups is None else np.asarray(groups).astype(str)
    if n > max_rows:
        i = np.sort(rng.choice(n, max_rows, replace=False)); y, M = y[i], M[i]; g = None if g is None else g[i]; n = max_rows
    lab = scan._folds(*scan._codes(g, n), n, k, seed); folds = [np.flatnonzero(lab == f) for f in np.unique(lab)]
    imp = np.zeros(len(names)); oof = np.full(n, y.mean()); models = []
    for te in folds:
        tr = np.setdiff1d(np.arange(n), te)
        if len(tr) < 20 or len(te) < 2: continue
        m = HistGradientBoostingRegressor(max_iter=150, max_depth=3, learning_rate=0.08, min_samples_leaf=max(5, len(tr) // 100), random_state=0).fit(M[tr], y[tr])
        pr = m.predict(M[te]); oof[te] = pr; sse = ((y[te] - pr) ** 2).sum(); models.append((m, te))
        for j in range(len(names)):
            d = 0.0
            for _ in range(repeats):
                Mp = M[te].copy(); Mp[:, j] = rng.permutation(Mp[:, j]); d += ((y[te] - m.predict(Mp)) ** 2).sum() - sse
            imp[j] += d / repeats
    tot = ((y - y.mean()) ** 2).sum() + EPS; imp = imp / tot; order = np.argsort(-imp); curves = {}; r2 = float(1 - ((y - oof) ** 2).sum() / tot)
    cg, Gg = scan._codes(g, n); nulls = []
    for _ in range(n_null):
        ys = scan.surrogate(rng, y, cg, Gg); o2 = np.full(n, ys.mean())
        for te in folds:
            tr = np.setdiff1d(np.arange(n), te)
            if len(tr) < 20 or len(te) < 2: continue
            o2[te] = HistGradientBoostingRegressor(max_iter=150, max_depth=3, learning_rate=0.08, min_samples_leaf=max(5, len(tr) // 100), random_state=0).fit(M[tr], ys[tr]).predict(M[te])
        nulls.append(1 - ((ys - o2) ** 2).sum() / (((ys - ys.mean()) ** 2).sum() + EPS))
    p_r2 = float((1 + sum(v >= r2 for v in nulls)) / (n_null + 1)) if n_null else 0.0; ok = p_r2 <= 0.05
    for j in (order[:curve_top] if ok else []):
        if imp[j] <= 0: continue
        qs = np.unique(np.quantile(M[:, j], np.linspace(0.05, 0.95, 10))); ys_ = []
        for v in qs:
            acc = 0.0; cnt = 0
            for m, te in models:
                Mp = M[te].copy(); Mp[:, j] = v; acc += m.predict(Mp).sum(); cnt += len(te)
            ys_.append(acc / max(cnt, 1))
        curves[names[j]] = dict(x=[float(v) for v in qs], y=[float(v) for v in ys_])
    return dict(importance={names[j]: float(imp[j]) if ok else 0.0 for j in range(len(names))}, raw_importance={names[j]: float(imp[j]) for j in range(len(names))},
                r2=r2, p_r2=p_r2, above_chance=bool(ok), curves=curves, top=names[int(order[0])] if len(names) and ok else None)


# ------------------------------------------------------------------------------------------ V5 contrast
def contrast(y, pred, obs_sd=None, groups=None, n_boot=400, seed=0):
    """Is the model too flat or too stretched? y = pred - obs. With stated measurement scatter obs_sd (scalar or per
    row) the slope of model on truth is estimated free of that scatter: s - 1 = (cov(y, obs) + sd^2) / (var(obs) - sd^2).
    Without it, only the bracket is used: flat needs cov(y, pred) < 0 (measurement scatter cannot fake that),
    stretched needs cov(y, obs) > 0 (model scatter cannot fake that). Interval 2.5-97.5 % over resampled groups."""
    y = np.asarray(y, float); pred = np.asarray(pred, float); obs = pred - y; n = len(y); c, G = scan._codes(groups, n)
    rng = np.random.default_rng(seed); v = 0.0 if obs_sd is None else float(np.mean(np.asarray(obs_sd, float) ** 2))

    def stats(i):
        yy, oo, pp = y[i], obs[i], pred[i]; co = np.cov(yy, oo)[0, 1]; cp = np.cov(yy, pp)[0, 1]
        return (co + v) / max(oo.var(ddof=1) - v, EPS), cp / (pp.var(ddof=1) + EPS), co / (oo.var(ddof=1) + EPS)
    s, sp, so = stats(np.arange(n)); B = np.array([stats(_boot_groups(rng, c, G, n)) for _ in range(n_boot)])
    q = lambda j: [float(a) for a in np.quantile(B[:, j], [0.025, 0.975])]
    if obs_sd is not None:
        lo, hi = q(0); call = "flat" if hi < 0 else "stretched" if lo > 0 else "none"; val = s
    else:
        call = "flat" if q(1)[1] < 0 else "stretched" if q(2)[0] > 0 else "none"; val = sp if call == "flat" else so if call == "stretched" else float("nan"); lo, hi = q(1) if call != "stretched" else q(2)
    return dict(call=call, slope_minus_1=float(val), lo=float(lo), hi=float(hi), on_pred=float(sp), on_obs=float(so),
                bland_altman=float(np.corrcoef(rankdata(y), rankdata((pred + obs) / 2))[0, 1]), corrected=obs_sd is not None)


# ------------------------------------------------------------------------------------ V6 detectable effect
def mde(n, G=0, levels=2, alpha=0.05, power=0.8):
    """Smallest rank correlation the screen finds `power` of the time. Between groups uses G points, inside groups
    n - G; each level is tested at alpha / levels (the screen doubles the smaller p)."""
    z = norm.isf(alpha / levels / 2) + norm.ppf(power); f = math.sqrt(1.06)
    one = lambda m: float(math.tanh(z * f / math.sqrt(m - 3))) if m > 5 else 1.0
    if not G: return dict(between=None, within=one(n) if levels == 1 else one(n))
    return dict(between=one(G), within=one(n - G) if n - G > 5 else None)


# ------------------------------------------------------------------------------------- V7 experiment read
def delta_screen(before, after, X, n_perm=9999, seed=0):
    """Paired runs at the same sites with a switch off and on. improvement = |before| - |after| per site; each input
    is ranked against it. Exact permutation up to 8 sites, else `n_perm` draws; fam_p is the largest-|rho| test."""
    b = np.asarray(before, float); a = np.asarray(after, float); d = np.abs(b) - np.abs(a); n = len(d); rng = np.random.default_rng(seed)
    names = [k for k in X if np.std(np.asarray(X[k], float)) > EPS]
    if n < 4 or not names: return dict(n=n, mean_gain=float(d.mean()) if n else 0.0, median_gain=float(_typ(b) - _typ(a)) if n else 0.0, helped=int((d > 0).sum()), inputs={}, fam_p=1.0)
    Z = scan._z(np.column_stack([rankdata(np.asarray(X[k], float)) for k in names])); zd = scan._z(rankdata(d)[:, None])[:, 0]
    obs = Z.T @ zd
    perms = np.array(list(itertools.permutations(range(n)))) if n <= 8 else np.array([rng.permutation(n) for _ in range(n_perm)])
    null = np.abs(zd[perms] @ Z); pv = (1 + (null >= np.abs(obs)[None, :] - 1e-12).sum(axis=0)) / (len(perms) + 1)
    fam = (1 + (null.max(axis=1) >= np.abs(obs).max() - 1e-12).sum()) / (len(perms) + 1)
    return dict(n=n, mean_gain=float(d.mean()), median_gain=float(_typ(b) - _typ(a)), helped=int((d > 0).sum()),
                inputs={k: dict(rho=float(r), p=float(p)) for k, r, p in zip(names, obs, pv)}, fam_p=float(fam))

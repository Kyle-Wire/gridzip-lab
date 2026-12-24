"""Size versus shape: is the model's pattern wrong, or right but the wrong size? (Protocol 56 W3, 24 Dec 2026)

The lead gate (`residuals.gate`) screens the miss y = model - measured against each input. When the model's pattern is
right but too weak or too strong (Madison street poles: model spread 0.5x the measured spread at night, 2x by day), the
miss is mostly -0.5 x (or +1 x) the measured pattern and correlates with everything the measurement correlates with, so
the gate names many "leads" that are one size error. These two passes separate the two questions:

  size_split      one best scale for the model's pattern (group bootstrap 90 %), the share of the squared miss a
                  scale alone removes, and the shape miss (scale x model - measured) to send to the gate next
  response_ratio  for each input: the model's within-group slope on the input over the measurement's (1 = right size,
                  2 = twice too strong, < 0 = wrong sign), with a group bootstrap 90 % interval

Both work on anomalies (each group's mean taken off obs, pred and inputs), so a level error per group (a city, a tile,
a storm) never shows up as a size error. Written fresh for gridzip-lab (numpy only); tested on planted tables in
`physlib/test_size.py` under the pass rules of physics/PROTOCOL-56.md.
"""
from __future__ import annotations

import numpy as np
from scipy.stats import norm, t as student

EPS = 1e-12


def widen(G):
    """Small-group widening of a group-bootstrap 90 % interval about its estimate (Protocol 56 A2): the plain
    percentile interval held the truth only 77-84 % of the time at 7 groups."""
    return float(student.ppf(0.95, max(G - 1, 1)) / norm.ppf(0.95) * np.sqrt(G / max(G - 1, 1)))


def _codes(groups, n):
    if groups is None: return np.zeros(n, int), 1
    _, c = np.unique(np.asarray(groups).astype(str), return_inverse=True)
    return c, int(c.max()) + 1


def _demean(v, c, G):
    v = np.asarray(v, float); m = np.bincount(c, weights=v, minlength=G) / np.maximum(np.bincount(c, minlength=G), 1)
    return v - m[c]


def _boot(rng, c, G):
    """Rows of a resample of whole groups (with replacement); a group drawn twice appears twice."""
    pick = rng.integers(0, G, G)
    return np.concatenate([np.flatnonzero(c == g) for g in pick])


def size_split(obs, pred, groups=None, n_boot=1000, seed=0):
    """Best single scale b for the model's anomalies (least squares of obs on b x pred, through 0), its group bootstrap
    90 % interval, the share of the squared miss that b alone removes, and the shape miss b x pred - obs.
    sd_ratio = SD(pred anomaly) / SD(obs anomaly) is the plain "size" number; r their correlation (the order)."""
    o = np.asarray(obs, float); p = np.asarray(pred, float); c, G = _codes(groups, len(o))
    o, p = _demean(o, c, G), _demean(p, c, G); rng = np.random.default_rng(seed)
    b = float((p * o).sum() / ((p * p).sum() + EPS)); bs = []
    for _ in range(n_boot):
        i = _boot(rng, c, G); bs.append((p[i] * o[i]).sum() / ((p[i] ** 2).sum() + EPS))
    lo, hi = np.quantile(bs, [0.05, 0.95]); w = widen(G); lo, hi = b - w * (b - lo), b + w * (hi - b); raw = ((p - o) ** 2).sum(); shp = b * p - o
    return dict(scale=b, lo=float(lo), hi=float(hi), sd_ratio=float(p.std() / (o.std() + EPS)),
                r=float(np.corrcoef(p, o)[0, 1]), size_share=float(1 - (shp ** 2).sum() / (raw + EPS)),
                shape_miss=shp, n=len(o), groups=G)


def _slopes(x, o, p, Z):
    """Slopes of o and p on x with the columns of Z (other inputs) held in (Z may have no columns)."""
    A = np.column_stack([x, Z]) if Z.shape[1] else x[:, None]
    co = np.linalg.lstsq(A, o, rcond=None)[0][0]; cp = np.linalg.lstsq(A, p, rcond=None)[0][0]
    return co, cp


def response_ratio(obs, pred, X, groups=None, hold=None, n_boot=1000, seed=0, min_obs_t=2.0):
    """For each input k: model slope / measured slope on k, within groups (anomalies), group bootstrap 90 %.

    hold: None = each input alone; "all" = every other input held in (multiple regression; use when inputs are
    correlated, e.g. built and tree shares); or a list of names to hold in.
    The ratio is only stated when the measured slope is clearly not zero (|t| >= min_obs_t with group-bootstrap SE);
    otherwise 'measured slope ~0' is reported with both slopes, since a ratio over ~0 means nothing.
    Verdicts: 'right size' (interval holds 1), 'too strong' (interval above 1), 'too weak' (between 0 and 1),
    'wrong sign' (interval below 0)."""
    o = np.asarray(obs, float); p = np.asarray(pred, float); c, G = _codes(groups, len(o))
    o, p = _demean(o, c, G), _demean(p, c, G); names = list(X)
    D = {k: _demean(np.asarray(X[k], float), c, G) for k in names}
    sd = {k: D[k].std() + EPS for k in names}; D = {k: D[k] / sd[k] for k in names}      # slopes per 1 SD of the input
    rng = np.random.default_rng(seed); boots = [_boot(rng, c, G) for _ in range(n_boot)]; out = {}; warn = None
    if hold == "all" and len(names) > 1:
        cn = np.linalg.cond(np.column_stack([D[k] for k in names]))
        if cn > 30: warn = f"inputs held together are nearly collinear (condition number {cn:.0f}; shares that sum to ~1?): drop one"
    for k in names:
        others = names if hold == "all" else (hold or [])
        Z = np.column_stack([D[j] for j in others if j != k]) if any(j != k for j in others) else np.zeros((len(o), 0))
        so, sp = _slopes(D[k], o, p, Z); bo, bp, br = [], [], []
        for i in boots:
            a, b_ = _slopes(D[k][i], o[i], p[i], Z[i]); bo.append(a); bp.append(b_); br.append(b_ / a if abs(a) > EPS else np.nan)
        bo = np.array(bo); t = so / (bo.std() + EPS); r = dict(obs_slope=float(so), model_slope=float(sp), obs_t=float(t), unit="per 1 SD of the input")
        if abs(t) < min_obs_t:
            r.update(ratio=None, lo=None, hi=None, verdict="measured slope ~0: ratio not defined"); out[k] = r; continue
        br = np.array(br); br = br[np.isfinite(br)]; lo, hi = np.quantile(br, [0.05, 0.95]); ratio = sp / so
        w = widen(G); lo, hi = ratio - w * (ratio - lo), ratio + w * (hi - ratio)
        v = "right size" if lo <= 1 <= hi else "wrong sign" if hi < 0 else "too strong" if lo > 1 else "too weak, sign unsure" if lo < 0 else "too weak"
        r.update(ratio=float(ratio), lo=float(lo), hi=float(hi), verdict=v); out[k] = r
    return dict(n=len(o), groups=G, hold=hold, widen=widen(G), warning=warn, inputs=out)

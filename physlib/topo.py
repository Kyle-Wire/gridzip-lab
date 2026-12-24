"""Topology of a residual field: blobs of miss that no input names (Protocol 56 section 3, 24 Dec 2026).

0-dimensional persistent homology on a k-nearest-neighbour graph of the scored points. Lower a water line from the
highest residual down: a hot blob is born at a local peak and dies when it merges with an older blob at a saddle; its
persistence = peak minus saddle. The same on minus the residual gives the cold blobs. A real compact hot spot is one
long-lived, wide blob; noise gives many short-lived, small ones. Statistic (A3): the largest threshold-free cluster score
(`tfce`: blob size integrated over water lines) on either side; the persistence pairs are kept as the description of
what was found. (The first form, the largest finite persistence, could not see a hot spot that holds its group's
highest point, because that blob never dies.)
Null: residual values shuffled inside groups on the same graph (the null `scan.structure` uses for Moran's I).

  persistence   the (birth, death) pairs for one side
  blobs         statistic, permutation p, and the top blobs with their members' centre, for both sides
  local_scan    the plain alternative: the largest |mean| of a point and its k neighbours, same null

Written fresh for gridzip-lab (numpy, scipy.spatial). Planted tests: physics/sweep56/planted_topo.py.
"""
from __future__ import annotations

import numpy as np

EPS = 1e-12


def _codes(groups, n):
    if groups is None: return np.zeros(n, int), 1
    _, c = np.unique(np.asarray(groups).astype(str), return_inverse=True)
    return c, int(c.max()) + 1


def knn_graph(coords, k=6, groups=None):
    """Undirected edges between each point and its k nearest neighbours (inside its own group when groups are given:
    groups are independent places, so blobs never cross between them)."""
    from scipy.spatial import cKDTree
    xy = np.asarray(coords, float); n = len(xy); c, G = _codes(groups, n); E = set()
    for g in range(G):
        idx = np.flatnonzero(c == g)
        if len(idx) < 2: continue
        kk = min(k, len(idx) - 1); _, ix = cKDTree(xy[idx]).query(xy[idx], k=kk + 1)
        for a, row in zip(idx, ix[:, 1:]):
            for b in idx[row]: E.add((min(a, b), max(a, b)))
    E = np.array(sorted(E), int).reshape(-1, 2); nb = [[] for _ in range(n)]
    for a, b in E: nb[a].append(b); nb[b].append(a)
    return [np.array(v, int) for v in nb]


def persistence(v, nb):
    """(birth, death, peak index) of every blob of the superlevel sets of v on the graph nb; the oldest blob of each
    connected piece of the graph has death = -inf."""
    v = np.asarray(v, float); n = len(v); order = np.argsort(-v, kind="stable"); parent = -np.ones(n, int); peak = np.arange(n)
    def find(a):
        while parent[a] != a: parent[a] = parent[parent[a]]; a = parent[a]
        return a
    out = []
    for i in order:
        parent[i] = i; roots = {find(j) for j in nb[i] if parent[j] >= 0}
        if not roots: continue
        roots = sorted(roots, key=lambda r: -v[peak[r]]); keep = roots[0]
        for r in roots[1:]:
            out.append((v[peak[r]], v[i], peak[r])); parent[r] = keep
        parent[i] = keep
    for r in {find(i) for i in range(n)}: out.append((v[peak[r]], -np.inf, peak[r]))
    return out


def _top(v, nb, m=1):
    pers = sorted([b - d for b, d, _ in persistence(v, nb) if np.isfinite(d)], reverse=True)
    pers += [0.0] * m; return pers[:m]


def _shuffle(rng, v, c, G):
    w = v.copy()
    for g in range(G):
        i = np.flatnonzero(c == g); w[i] = v[rng.permutation(i)]
    return w


def tfce(v, nb, dh=0.1, E=0.5, H=2.0):
    """Threshold-free cluster score per point: the sum over water lines h > 0 of (size of the point's blob at h)^E x
    h^H x dh. A blob that stays big as the line rises scores high; scattered peaks do not. (The same idea is used in
    brain imaging under the name TFCE; written here from the definition above.)"""
    v = np.asarray(v, float); n = len(v); out = np.zeros(n); top = v.max()
    for h in np.arange(dh, top + dh, dh):
        on = v >= h
        if not on.any(): break
        parent = np.where(on, np.arange(n), -1)
        def find(a):
            while parent[a] != a: parent[a] = parent[parent[a]]; a = parent[a]
            return a
        for i in np.flatnonzero(on):
            for j in nb[i]:
                if on[j]:
                    a, b = find(i), find(j)
                    if a != b: parent[b] = a
        r = np.array([find(i) if on[i] else -1 for i in range(n)]); sz = np.bincount(r[on], minlength=n)
        out[on] += sz[r[on]] ** E * h ** H * dh
    return out


def blobs(e, coords, groups=None, k=6, n_perm=499, seed=0, demean=True):
    """Largest hot and cold blob persistence of the residual e, each against values shuffled inside groups on the same
    graph; p = the two-sided family p (largest of the two sides). Residuals are standardised (and group means taken
    off when demean=True) so persistence is in SDs."""
    e = np.asarray(e, float); n = len(e); c, G = _codes(groups, n); rng = np.random.default_rng(seed)
    if demean: e = e - (np.bincount(c, weights=e, minlength=G) / np.maximum(np.bincount(c, minlength=G), 1))[c]
    e = (e - e.mean()) / (e.std() + EPS); nb = knn_graph(coords, k, groups)
    stat = lambda w: (tfce(w, nb).max(), tfce(-w, nb).max())          # Protocol 56 A3: cluster score, not top persistence
    st = np.array(stat(e)); nl = np.empty((n_perm, 2))
    for i in range(n_perm):
        nl[i] = stat(_shuffle(rng, e, c, G))
    p_side = (1 + (nl >= st - EPS).sum(0)) / (n_perm + 1); mx = nl.max(1)
    fam = float((1 + (mx >= st.max() - EPS).sum()) / (n_perm + 1))
    xy = np.asarray(coords, float); tops = []
    for side, s in (("hot", 1), ("cold", -1)):
        pr = sorted([(b - d, j) for b, d, j in persistence(s * e, nb) if np.isfinite(d)], reverse=True)[:3]
        tops += [dict(side=side, persistence=float(p_), peak_xy=[float(a) for a in xy[j]], group=int(c[j])) for p_, j in pr]
    return dict(n=n, groups=G, k=k, hot=float(st[0]), cold=float(st[1]), p_hot=float(p_side[0]), p_cold=float(p_side[1]),
                fam_p=fam, null_95=float(np.quantile(mx, 0.95)), top=tops)


def local_scan(e, coords, groups=None, k=6, n_perm=499, seed=0, demean=True):
    """The plain alternative to `blobs`: the largest |mean of a point and its k neighbours| (a fixed-size window scan),
    against values shuffled inside groups."""
    e = np.asarray(e, float); n = len(e); c, G = _codes(groups, n); rng = np.random.default_rng(seed)
    if demean: e = e - (np.bincount(c, weights=e, minlength=G) / np.maximum(np.bincount(c, minlength=G), 1))[c]
    e = (e - e.mean()) / (e.std() + EPS); nb = knn_graph(coords, k, groups)
    W = [np.r_[i, nb[i]] for i in range(n)]
    stat = lambda v: max(abs(v[w].mean()) for w in W)
    s = stat(e); nl = np.array([stat(_shuffle(rng, e, c, G)) for _ in range(n_perm)])
    return dict(stat=float(s), fam_p=float((1 + (nl >= s - EPS).sum()) / (n_perm + 1)), null_95=float(np.quantile(nl, 0.95)))

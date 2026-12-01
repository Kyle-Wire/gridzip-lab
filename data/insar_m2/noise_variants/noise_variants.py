"""Noise-benchmark variants from the committed points tables (reported only, nothing graded; 30 Nov 2026).

python -I noise_variants.py <gridzip-lab data dir> <out dir>

For each site's points table: the uniform-random points only (within_2km_of_station False, so the dense station
clusters do not dominate the short bins), then pairs by distance as validate/noise_benchmark.py draws them on the
grid (random anchor, partner in the bin, |rate_a - rate_b|, 68th percentile per bin, 5 mm/yr), seed 20261116.

  i    as fixed: temporal coherence >= 0.4, every cell
  ii   bridged cells out
  iii  temporal coherence >= 0.7
  iv   split-half: (rate over the first half of the dates - rate over the second half) / sqrt(2), floor 0.4;
       a straight-line motion cancels, so what is left is noise plus any change of rate between the halves
  v    Pawnee only: (i) less the cells whose 1 km tile, by method 1 (data/insar_m1, median rate of the tile's
       points), differs from the scene median by more than 2 mm/yr; tiles with fewer than 5 method-1 points are kept

Points, not the grid: the short bins use the points' local density, so the figures are close to, not equal to, the
harness's grid figures; the harness's own (i) and (iii) are listed beside them where the project still exists.
"""
import json
import sys
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

D, OUT = Path(sys.argv[1]), Path(sys.argv[2])
OUT.mkdir(parents=True, exist_ok=True)
EDGES = (0.1, 0.2, 0.5, 1.0, 2.0, 5.0, 10.0, 20.0, 50.0)
NPAIRS, MINP, SEED, REQ = 50_000, 1_000, 20261116, 5.0


def xy_km(lat, lon, lat0, lon0):
    return np.c_[(lon - lon0) * 111.32 * np.cos(np.radians(lat0)), (lat - lat0) * 110.57]


def bins(val, xy, ok, seed=SEED):
    rng = np.random.default_rng(seed)
    idx = np.flatnonzero(ok & np.isfinite(val))
    P, v = xy[idx], val[idx]
    tree = cKDTree(P)
    rows = []
    for lo, hi in zip(EDGES[:-1], EDGES[1:]):
        res = []
        if hi <= 1.0:                                  # short bins: neighbours from the tree
            a = rng.choice(P.shape[0], size=min(NPAIRS * 2, P.shape[0]), replace=False)
            for i, nb in zip(a, tree.query_ball_point(P[a], hi)):
                nb = np.asarray(nb)
                if nb.size == 0:
                    continue
                d = np.hypot(*(P[nb] - P[i]).T)
                nb = nb[(d >= lo) & (d < hi)]
                if nb.size:
                    res.append(abs(v[i] - v[rng.choice(nb)]))
                if len(res) >= NPAIRS:
                    break
        else:                                          # long bins: random partners, kept when inside the bin
            for _ in range(40):
                a = rng.integers(0, P.shape[0], 400_000)
                b = rng.integers(0, P.shape[0], 400_000)
                d = np.hypot(*(P[a] - P[b]).T)
                k = (d >= lo) & (d < hi)
                res.extend(np.abs(v[a[k]] - v[b[k]]).tolist())
                if len(res) >= NPAIRS:
                    break
        res = np.asarray(res[:NPAIRS])
        rows.append({"bin_km": f"{lo:g}-{hi:g}", "pairs": int(res.size),
                     "p68": round(float(np.quantile(res, 0.68)), 2) if res.size >= MINP else None})
    tested = [r["p68"] for r in rows if r["p68"] is not None]
    return {"cells": int(idx.size), "bins": rows, "worst_p68": max(tested) if tested else None,
            "meets": bool(tested) and max(tested) <= REQ}


def split_half(z):
    s = z["series_0p1mm"].astype(float)
    s[s <= -32767] = np.nan
    s /= 10.0
    t = np.array([np.datetime64(f"{d[:4]}-{d[4:6]}-{d[6:]}") for d in z["dates"].astype(str)])
    ty = (t - t[0]).astype(float) / 365.25
    h = ty.size // 2

    def rate(Y, x):
        m = np.isfinite(Y)
        n = m.sum(1)
        X = np.where(m, x, 0.0)
        Yf = np.where(m, Y, 0.0)
        xm, ym = X.sum(1) / n, Yf.sum(1) / n
        cov = (np.where(m, (x - xm[:, None]) * (Y - ym[:, None]), 0.0)).sum(1)
        var = (np.where(m, (x - xm[:, None]) ** 2, 0.0)).sum(1)
        r = cov / var
        r[n < 10] = np.nan
        return r
    return (rate(s[:, :h], ty[:h]) - rate(s[:, h:], ty[h:])) / np.sqrt(2.0), str(z["dates"][h - 1]), str(z["dates"][h])


SITES = {"houston_br1_a": D / "insar_hou/br1_a_points.npz",
         "pawnee_v2_fix": D / "insar_m2/fix_rerun/v2_fix_points.npz",
         "las_vegas_br1_a": D / "insar_lv/br1_a_points.npz"}
m1 = np.load(D / "insar_m1/m1_pawnee_points.npz")
out = {}
for name, f in SITES.items():
    z = np.load(f)
    lat, lon = z["lat"].astype(float), z["lon"].astype(float)
    xy = xy_km(lat, lon, lat.mean(), lon.mean())
    tc, rate = z["temporal_coherence"].astype(float), z["rate_mm_yr"].astype(float)
    uni = ~z["within_2km_of_station"].astype(bool)
    f04, f07 = uni & (tc >= 0.4), uni & (tc >= 0.7)
    sh, end1, start2 = split_half(z)
    rec = {"points_used_note": "uniform-random points only (not the 2 km station clusters)",
           "i_as_fixed": bins(rate, xy, f04),
           "ii_bridged_out": bins(rate, xy, f04 & ~z["bridged"].astype(bool)),
           "iii_floor_0p7": bins(rate, xy, f07),
           "iv_split_half": {**bins(sh, xy, f04), "halves": f"dates to {end1} | from {start2}"}}
    if name.startswith("pawnee"):
        mxy = xy_km(m1["lat"].astype(float), m1["lon"].astype(float), lat.mean(), lon.mean())
        mr = m1["rate_mm_yr"].astype(float)
        mu = ~m1["within_2km_of_station"].astype(bool) & np.isfinite(mr)
        med = np.nanmedian(mr[mu])
        tile = lambda q: (np.floor(q[:, 0]).astype(int) * 1000 + np.floor(q[:, 1]).astype(int))   # noqa: E731
        tk = tile(mxy[mu])
        moving = set()
        for k in np.unique(tk):
            r = mr[mu][tk == k]
            if r.size >= 5 and abs(np.median(r) - med) > 2.0:
                moving.add(int(k))
        mv = np.isin(tile(xy), list(moving))
        rec["v_m1_moving_tiles_out"] = {**bins(rate, xy, f04 & ~mv), "tiles_moving": len(moving),
                                        "tiles_total": int(np.unique(tk).size), "scene_median_m1_mm_yr": round(float(med), 2),
                                        "points_excluded": int((f04 & mv).sum())}
    out[name] = rec
    print(name, {k: v.get("worst_p68") for k, v in rec.items() if isinstance(v, dict)})
(OUT / "noise_variants.json").write_text(json.dumps(out, indent=1))

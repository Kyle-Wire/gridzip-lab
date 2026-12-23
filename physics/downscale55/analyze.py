"""Protocol 55D analysis: blur HRRR to 27 km, rebuild with the fine map, score (perfect-model part, bits, lawsearch,
geographic weighting). Written fresh for gridzip-lab. Usage: python physics/downscale55/analyze.py <cache> <out_dir>
"""
from __future__ import annotations

import json
import lzma
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import ndimage
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.linear_model import Ridge

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
sys.path.insert(0, str(Path(__file__).resolve().parent))
import fetch as F  # noqa: E402
from codelen import lawsearch as LS  # noqa: E402

B = F.BLOCK
VARS = ("T", "Td", "WS", "R")
STEP = {"T": 0.1, "Td": 0.1, "WS": 0.1, "R": 0.1}  # coding step: K, K, m/s, mm
LAPSE = {"T": -6.5e-3, "Td": -2.0e-3}             # K/m, protocol P1
ZB = 60.0                                            # m, blending height for the log-law swap (protocol P1)
RNG = np.random.default_rng(20261218)


# ------------------------------------------------------------------------------------------------ grid helpers
def coarse(f):
    """Block mean over 9 x 9 (last two axes)."""
    s = f.shape
    return np.nanmean(f.reshape(s[:-2] + (s[-2] // B, B, s[-1] // B, B)), axis=(-3, -1))


def up(c, shape):
    """Bilinear from block centres back to the fine grid (flat beyond the outer centres)."""
    ii = (np.arange(shape[0]) - (B - 1) / 2) / B
    jj = (np.arange(shape[1]) - (B - 1) / 2) / B
    I, J = np.meshgrid(ii, jj, indexing="ij")
    if c.ndim == 2:
        return ndimage.map_coordinates(c, [I, J], order=1, mode="nearest")
    return np.stack([ndimage.map_coordinates(x, [I, J], order=1, mode="nearest") for x in c])


def blur(f):
    return up(coarse(f), f.shape[-2:])


# ------------------------------------------------------------------------------------------------ data
def load(cache, name):
    z = np.load(cache / "hrrr" / f"{name}.npz")
    win = tuple(z["win"])
    times = pd.to_datetime(z["times"], utc=True)
    rtimes = pd.to_datetime(z["rain_times"], utc=True)
    fields = {"T": z["TMP"], "Td": z["DPT"], "WS": np.hypot(z["UGRD"], z["VGRD"]),
              "R": z["rain"].astype(np.float32)}
    fields["R"] = np.where(fields["R"] < 0, 0, fields["R"])
    st = {k[2:]: z[k].astype(np.float32) for k in z.files if k.startswith("S_")}
    return win, times, rtimes, fields, st


def static_features(st, win):
    h, land = st["HGT"], np.clip(st["LAND"], 0, 1)
    z0 = np.clip(st["SFCR"], 2e-4, 2.0)
    lz0 = np.log(z0)
    shp = h.shape
    dist_w = ndimage.distance_transform_edt(land > 0.5) * 3.0  # km to water (0 on water)
    dist_l = ndimage.distance_transform_edt(land <= 0.5) * 3.0  # km to land (0 on land)
    gy, gx = np.gradient(h, 3000.0)
    i, j = np.meshgrid(np.arange(shp[0]) + win[0], np.arange(shp[1]) + win[2], indexing="ij")
    lat, lon = F.latlon(i, j)
    S = {
        "dz": h - blur(h), "tpi3": h - ndimage.uniform_filter(h, 3, mode="nearest"),
        "tpi7": h - ndimage.uniform_filter(h, 7, mode="nearest"), "slope": np.hypot(gx, gy),
        "asp_s": np.arctan2(gy, gx), "land": land, "dland": land - blur(land), "lz0": lz0, "dlz0": lz0 - blur(lz0),
        "veg": st["VEG"], "dveg": st["VEG"] - blur(st["VEG"]), "dwat": np.minimum(dist_w, 60) - np.minimum(dist_l, 60),
    }
    S["asp_c"], S["asp_s"] = np.cos(S["asp_s"]), np.sin(S["asp_s"])
    return S, lat, lon, z0


def solar_local_hour(times, lon):
    return ((times.hour.values[:, None, None] + lon[None] / 15.0) % 24)


class Box:
    def __init__(self, cache, name):
        self.name = name
        self.win, self.times, self.rtimes, self.f, st = load(cache, name)
        self.S, self.lat, self.lon, self.z0 = static_features(st, self.win)
        self.st = st
        self.shape = self.S["dz"].shape
        self.c = {v: coarse(self.f[v]) for v in VARS}
        self.b0 = {v: up(self.c[v], self.shape) for v in VARS}
        self.train = (self.times.dayofyear % 16 == 0)
        self.rtrain = ((self.rtimes - pd.Timedelta("1h")).dayofyear % 16 == 0)
        ti, tj = np.meshgrid(np.arange(self.shape[0]) // 27, np.arange(self.shape[1]) // 27, indexing="ij")
        self.tile = (ti + tj) % 2  # checkerboard of 3 x 3 coarse-cell tiles

    def times_of(self, v):
        return self.rtimes if v == "R" else self.times

    def mask_t(self, v):
        return self.rtrain if v == "R" else self.train

    def design(self, v, c=None, b0=None):
        """Feature cube (time, y, x, k) for variable v; c / b0 override the coarse input (ERA5 feed)."""
        c = self.c if c is None else c
        b0 = self.b0 if b0 is None else b0
        t = self.times_of(v)
        nt = len(t)
        lh = solar_local_hour(t, self.lon)
        cols = [np.broadcast_to(self.S[k], (nt,) + self.shape) for k in self.S]
        names = list(self.S)
        cols += [np.sin(2 * np.pi * lh / 24), np.cos(2 * np.pi * lh / 24)]
        names += ["lh_s", "lh_c"]
        doy = t.dayofyear.values[:, None, None] * np.ones((1,) + self.shape)
        cols += [np.sin(2 * np.pi * doy / 365.25), np.cos(2 * np.pi * doy / 365.25)]
        names += ["doy_s", "doy_c"]
        others = [v] if v == "R" else ["T", "Td", "WS"]
        for o in others:
            bo = b0[o]
            gy, gx = np.gradient(bo, axis=(1, 2))
            cell = np.repeat(np.repeat(c[o], B, 1), B, 2)
            cols += [bo, gx, gy, cell - bo]
            names += [f"b0_{o}", f"gx_{o}", f"gy_{o}", f"cell_{o}"]
        X = np.stack([np.asarray(a, np.float32) for a in cols], -1)
        return X, names

    def physics(self, v, b0=None):
        b0 = self.b0 if b0 is None else b0
        if v in LAPSE:
            return b0[v] + LAPSE[v] * self.S["dz"][None]
        if v == "WS":
            z0f = self.z0
            z0c = np.exp(blur(np.log(z0f)))
            fac = (np.log(10 / z0f) / np.log(ZB / z0f)) * (np.log(ZB / z0c) / np.log(10 / z0c))
            return b0[v] * fac[None]
        return b0[v].copy()


# ------------------------------------------------------------------------------------------------ learners
def fit_gbm(X, y, n=300_000):
    k = RNG.choice(len(y), min(n, len(y)), replace=False)
    m = HistGradientBoostingRegressor(max_iter=300, learning_rate=0.1, max_leaf_nodes=63, min_samples_leaf=50,
                                      l2_regularization=1.0, random_state=0)
    m.fit(X[k], y[k])
    return m


def ridge_design(X, names):
    lh_c = X[:, names.index("lh_c")]
    night = (lh_c > 0.2).astype(np.float32)  # local hour roughly 19-05
    stat = [names.index(k) for k in ("dz", "tpi3", "tpi7", "slope", "land", "dland", "dlz0", "dveg", "dwat")]
    base = X[:, stat]
    return np.hstack([X, base * night[:, None], night[:, None]])


def fit_ridge(X, y, names, n=400_000):
    k = RNG.choice(len(y), min(n, len(y)), replace=False)
    Z = ridge_design(X[k], names)
    mu, sd = Z.mean(0), Z.std(0) + 1e-6
    m = Ridge(alpha=1.0).fit((Z - mu) / sd, y[k])
    return lambda XX: m.predict((ridge_design(XX, names) - mu) / sd)


def predict(m, X, chunk=2_000_000):
    out = np.empty(len(X), np.float32)
    for a in range(0, len(X), chunk):
        out[a:a + chunk] = m(X[a:a + chunk]) if callable(m) and not hasattr(m, "predict") else m.predict(X[a:a + chunk])
    return out


# ------------------------------------------------------------------------------------------------ scoring
def day_keys(times):
    return (times - pd.Timedelta("1s")).normalize() if False else times.normalize()


def recovered(err_m, err_0, days, n_boot=1000):
    """1 - SSE_m / SSE_0 over test rows; day-block bootstrap 90 % interval. err_* shape (t, pix)."""
    sm = np.nansum(err_m ** 2, axis=1)
    s0 = np.nansum(err_0 ** 2, axis=1)
    ud, inv = np.unique(days, return_inverse=True)
    dm, d0 = np.bincount(inv, sm), np.bincount(inv, s0)
    pt = 1 - dm.sum() / d0.sum()
    bs = []
    for _ in range(n_boot):
        k = RNG.integers(0, len(ud), len(ud))
        bs.append(1 - dm[k].sum() / d0[k].sum())
    lo, hi = np.percentile(bs, [5, 95])
    return float(pt), float(lo), float(hi)


def gauss_bits(err, step):
    """Mean bits per reading to code the errors at `step` under one Gaussian (codelen bins and escape)."""
    e = err[np.isfinite(err)].astype(np.float64)
    if len(e) > 400_000:
        e = RNG.choice(e, 400_000, replace=False)
    sd = max(float(np.sqrt(np.mean(e ** 2))), step / 2)
    lim = max(50.0, float(np.abs(e).max()) + 1)
    g = LS.Grid(step, -lim, lim)
    return float(LS.bits_gaussian(e, 0.0, sd, g).mean())


def map_bits(st):
    """lzma size of the static map at fixed steps (HGT 1 m, LAND 0.01, ln z0 0.01, VEG 1 %), in bits."""
    parts = [np.rint(st["HGT"]).astype(np.int16), np.rint(np.clip(st["LAND"], 0, 1) * 100).astype(np.int8),
             np.rint(np.log(np.clip(st["SFCR"], 2e-4, 2)) * 100).astype(np.int16),
             np.rint(st["VEG"]).astype(np.int8)]
    return 8 * sum(len(lzma.compress(p.tobytes(), preset=9)) for p in parts)


# ------------------------------------------------------------------------------------------------ main
def run(cache: Path, out: Path):
    out.mkdir(parents=True, exist_ok=True)
    boxes = {n: Box(cache, n) for n in F.BOXES}
    rows, bits_rows, store = [], [], {}
    designs = {}
    for n, bx in boxes.items():
        for v in VARS:
            X, names = bx.design(v)
            designs[(n, v)] = (X.reshape(-1, X.shape[-1]), names)
    t0 = time.time()
    for n, bx in boxes.items():
        for v in VARS:
            X, names = designs[(n, v)]
            nt = len(bx.times_of(v))
            fine, b0 = bx.f[v], bx.b0[v]
            r = (fine - b0).reshape(-1)
            trm = np.repeat(bx.mask_t(v), np.prod(bx.shape))
            tile = np.tile(bx.tile.reshape(-1), nt)
            ok = np.isfinite(r)
            te = ~bx.mask_t(v)
            days = bx.times_of(v)[te].normalize().values if v != "R" else \
                (bx.rtimes[te] - pd.Timedelta("1h")).normalize().values
            e0 = (fine - b0)[te].reshape(te.sum(), -1)
            preds = {"P1": (bx.physics(v) - b0).reshape(-1)}
            # (a) same pixels, test days
            tr = trm & ok
            preds["L1"] = predict(fit_ridge(X[tr], r[tr], names), X)
            g = fit_gbm(X[tr], r[tr])
            preds["G1"] = predict(g, X)
            store[(n, v, "G1")] = g
            # (b) held-out tiles
            trb = tr & (tile == 0)
            preds["G1_tiles"] = predict(fit_gbm(X[trb], r[trb]), X)
            preds["L1_tiles"] = predict(fit_ridge(X[trb], r[trb], names), X)
            # (c) transfer: train on the other two boxes
            Xs, ys = [], []
            for m2, bx2 in boxes.items():
                if m2 == n:
                    continue
                X2, _ = designs[(m2, v)]
                r2 = (bx2.f[v] - bx2.b0[v]).reshape(-1)
                tr2 = np.repeat(bx2.mask_t(v), np.prod(bx2.shape)) & np.isfinite(r2)
                k = RNG.choice(np.where(tr2)[0], 200_000, replace=False)
                Xs.append(X2[k]); ys.append(r2[k])
            preds["G1_transfer"] = predict(fit_gbm(np.concatenate(Xs), np.concatenate(ys)), X)
            # O1 static oracle from the test days themselves (per pixel, per UTC hour; rain: per pixel)
            rr = (fine - b0)
            hrs = bx.times_of(v).hour.values
            o1 = np.zeros_like(rr)
            groups = [np.ones(nt, bool)] if v == "R" else [hrs == h for h in F.HOURS]
            for gmask in groups:
                o1[gmask] = np.nanmean(rr[gmask & te], axis=0)[None]
            preds["O1"] = o1.reshape(-1)
            for meth, p in preds.items():
                pm = p.reshape((nt,) + bx.shape)[te].reshape(te.sum(), -1)
                em = e0 - pm
                sel = slice(None)
                if meth.endswith("_tiles"):
                    sel = bx.tile.reshape(-1) == 1
                    pt, lo, hi = recovered(em[:, sel], e0[:, sel], days)
                else:
                    pt, lo, hi = recovered(em, e0, days)
                mae0 = float(np.nanmean(np.abs(e0[:, sel])))
                maem = float(np.nanmean(np.abs(em[:, sel])))
                rows.append(dict(box=n, var=v, method=meth, recovered=pt, lo90=lo, hi90=hi, mae_b0=mae0,
                                 mae=maem, rmse_b0=float(np.sqrt(np.nanmean(e0[:, sel] ** 2))),
                                 rmse=float(np.sqrt(np.nanmean(em[:, sel] ** 2)))))
                if meth in ("P1", "G1", "O1"):
                    bits_rows.append(dict(box=n, var=v, method=meth, bits_b0=gauss_bits(e0, STEP[v]),
                                          bits=gauss_bits(em, STEP[v])))
            if v == "R":  # wet hours only (coarse cell has rain)
                wet = (bx.c["R"][te] > 0.1)
                wetf = np.repeat(np.repeat(wet, B, 1), B, 2).reshape(te.sum(), -1)
                for meth in ("G1", "O1"):
                    pm = preds[meth].reshape((nt,) + bx.shape)[te].reshape(te.sum(), -1)
                    em = np.where(wetf, e0 - pm, np.nan)
                    pt, lo, hi = recovered(em, np.where(wetf, e0, np.nan), days)
                    rows.append(dict(box=n, var="R_wet", method=meth, recovered=pt, lo90=lo, hi90=hi,
                                     mae_b0=float(np.nanmean(np.abs(np.where(wetf, e0, np.nan)))),
                                     mae=float(np.nanmean(np.abs(em)))))
            # keep test-day fields for the maps and the stations stage
            np.savez_compressed(out / f"pred_{n}_{v}.npz", fine=fine[te].astype(np.float16),
                                b0=b0[te].astype(np.float16),
                                G1=(b0 + preds["G1"].reshape((nt,) + bx.shape))[te].astype(np.float16),
                                P1=(b0 + preds["P1"].reshape((nt,) + bx.shape))[te].astype(np.float16))
            print(f"{n} {v} done {time.time() - t0:.0f}s", flush=True)
    res = pd.DataFrame(rows)
    res.to_csv(out / "recovered.csv", index=False)
    bits = pd.DataFrame(bits_rows)
    bits["saved"] = bits["bits_b0"] - bits["bits"]
    hours_year = {"T": 8760, "Td": 8760, "WS": 8760, "R": 8760}
    mb = {n: map_bits(bx.st) / np.prod(bx.shape) for n, bx in boxes.items()}
    bits["map_bits_per_px"] = bits["box"].map(mb)
    bits["map_bits_per_px_hour_1yr"] = bits["map_bits_per_px"] / bits["var"].map(hours_year)
    bits.to_csv(out / "bits.csv", index=False)
    lawsearch(boxes, out)
    geoweight(boxes, store, designs, out)
    import pickle
    with open(out / "models.pkl", "wb") as f:
        pickle.dump({k: m for k, m in store.items()}, f)
    print(res.pivot_table(index=["var", "method"], columns="box", values="recovered").round(3).to_string())
    print(bits.round(3).to_string())


def lawsearch(boxes, out):
    """MDL search for the temperature detail law, pooled train days of all boxes (night split by local hour)."""
    ys, cols = [], {k: [] for k in ("dz", "dz_night", "dland", "dwat", "tpi7", "tpi7_night", "dlz0", "dveg")}
    for bx in boxes.values():
        r = (bx.f["T"] - bx.b0["T"])[bx.train]
        lh = solar_local_hour(bx.times[bx.train], bx.lon)
        night = ((lh < 5) | (lh >= 19)).astype(np.float32)
        k = RNG.choice(r.size, 15_000, replace=False)
        ys.append(r.reshape(-1)[k])
        S = {kk: np.broadcast_to(bx.S[kk], r.shape).reshape(-1)[k] for kk in ("dz", "dland", "dwat", "tpi7", "dlz0",
                                                                               "dveg")}
        nn = night.reshape(-1)[k]
        for kk in ("dz", "dland", "dwat", "tpi7", "dlz0", "dveg"):
            cols[kk].append(S[kk])
        cols["dz_night"].append(S["dz"] * nn)
        cols["tpi7_night"].append(S["tpi7"] * nn)
    y = np.concatenate(ys).astype(np.float64)
    lib = {k: np.concatenate(v).astype(np.float64) for k, v in cols.items()}
    g = LS.Grid(0.1, -40, 40)
    best, n = LS.search(lib, y, g, max_terms=3, keep=10)
    rows = [dict(terms=" + ".join(b["terms"]) if b["terms"] else "(intercept)", total_bits=b["total_bits"],
                 bits_per_reading=b["total_bits"] / len(y), params=json.dumps(b["fit_coef"]))
            for b in best]
    pd.DataFrame(rows).to_csv(out / "lawsearch_T.csv", index=False)
    json.dump({"n_formulas": n, "n_readings": len(y), "best": {k: v for k, v in best[0].items() if k in ("terms", "total_bits", "bits_per_reading", "fit_coef", "sd")}},
              open(out / "lawsearch_T.json", "w"), indent=1, default=str)


def geoweight(boxes, store, designs, out, L=40.0, lam=0.2, hscale=150.0):
    """Pseudo-stations at ASOS points in the HRRR world: spread G1's station errors by distance (W-d) or by distance
    x similarity (W-s); score at every other pixel on test days."""
    st = pd.read_csv(Path(sys.argv[1]) / "stations.csv")
    rows = []
    for n, bx in boxes.items():
        s = st[st.box == n]
        fi, fj = F.ij(s.LAT.values, s.LON.values)
        pi = np.rint(fi - bx.win[0]).astype(int)
        pj = np.rint(fj - bx.win[2]).astype(int)
        inside = (pi >= 0) & (pi < bx.shape[0]) & (pj >= 0) & (pj < bx.shape[1])
        pi, pj = pi[inside], pj[inside]
        lat, lon = bx.lat, bx.lon
        dkm = np.stack([np.hypot((lat - lat[a, b]) * 111.2, (lon - lon[a, b]) * 111.2 * np.cos(np.radians(lat)))
                        for a, b in zip(pi, pj)])  # (ns, y, x)
        h = bx.st["HGT"]
        land = bx.S["land"] > 0.5
        lz0 = bx.S["lz0"]
        wd = np.exp(-(dkm / L) ** 2)
        sim = np.stack([np.exp(-((h - h[a, b]) / hscale) ** 2) * np.where(land == land[a, b], 1.0, 0.3)
                        * np.exp(-0.5 * (lz0 - lz0[a, b]) ** 2) for a, b in zip(pi, pj)])
        ws = wd * sim
        mask = np.ones(bx.shape, bool)
        mask[pi, pj] = False
        for v in ("T", "Td", "WS"):
            z = np.load(out / f"pred_{n}_{v}.npz")
            fine, g1 = z["fine"].astype(np.float32), z["G1"].astype(np.float32)
            e = fine - g1                       # (t, y, x)
            es = e[:, pi, pj]                   # (t, ns)
            res = {"G1": e}
            for nm, w in (("W-d", wd), ("W-s", ws)):
                corr = np.einsum("ts,syx->tyx", es, w) / (w.sum(0)[None] + lam)
                res[nm] = e - corr
            base = np.mean(res["G1"][:, mask] ** 2)
            for nm, ee in res.items():
                rows.append(dict(box=n, var=v, method=nm, n_stations=int(len(pi)),
                                 mse=float(np.mean(ee[:, mask] ** 2)),
                                 gain_vs_G1=float(1 - np.mean(ee[:, mask] ** 2) / base)))
    pd.DataFrame(rows).to_csv(out / "geoweight.csv", index=False)


if __name__ == "__main__":
    run(Path(sys.argv[1]), Path(sys.argv[2]))

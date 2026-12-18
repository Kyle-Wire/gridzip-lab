"""Protocol 55D real-station stage (DEV): downscalers fed by blurred HRRR and by real ERA5, scored at ASOS.
Written fresh for gridzip-lab. Usage: python physics/downscale55/stations.py <cache> <out_dir>
"""
from __future__ import annotations

import pickle
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import ndimage
from scipy.interpolate import RegularGridInterpolator

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
sys.path.insert(0, str(Path(__file__).resolve().parent))
import analyze as A  # noqa: E402
import fetch as F  # noqa: E402

OBS = {"T": "t", "Td": "td", "WS": "ws"}


def at(field, fi, fj):
    """Bilinear sample of (t, y, x) at fractional points -> (t, n)."""
    return np.stack([ndimage.map_coordinates(f, [fi, fj], order=1, mode="nearest") for f in field])


def era5_on(bx, e5):
    lat, lon = e5["lat"], e5["lon"]
    o = np.argsort(lat)
    pts = np.stack([bx.lat.reshape(-1), bx.lon.reshape(-1)], -1)
    t5 = pd.to_datetime(e5["times"]).tz_localize("UTC")
    idx = pd.Index(t5).get_indexer(bx.times)
    assert (idx >= 0).all(), "ERA5 hour missing"
    out = {}
    for v, keys in (("T", ["t2m"]), ("Td", ["d2m"]), ("WS", ["u10", "v10"])):
        arrs = [e5[k][idx][:, o] for k in keys]
        fields = []
        for t in range(len(idx)):
            vals = [RegularGridInterpolator((lat[o], lon), a[t])(pts).reshape(bx.shape) for a in arrs]
            fields.append(vals[0] if len(vals) == 1 else np.hypot(*vals))
        out[v] = np.stack(fields).astype(np.float32)
    return out


def run(cache: Path, out: Path):
    st = pd.read_csv(cache / "stations.csv")
    e5 = np.load(cache / "era5.npz")
    models = pickle.load(open(out / "models.pkl", "rb"))
    rows = []
    for n in F.BOXES:
        bx = A.Box(cache, n)
        te = ~bx.train
        tt = bx.times[te]
        s = st[st.box == n].copy()
        fi, fj = F.ij(s.LAT.values, s.LON.values)
        fi, fj = fi - bx.win[0], fj - bx.win[2]
        ok = (fi >= 0) & (fi <= bx.shape[0] - 1) & (fj >= 0) & (fj <= bx.shape[1] - 1)
        s, fi, fj = s[ok], fi[ok], fj[ok]
        # ERA5 feed: ERA5 bilinear to 3 km, then the same 27 km block means as the blurred HRRR
        e_fine = era5_on(bx, e5)
        c5 = {v: A.coarse(e_fine[v]) for v in ("T", "Td", "WS")}
        b5 = {v: A.up(c5[v], bx.shape) for v in c5}
        c5["R"], b5["R"] = bx.c["R"], bx.b0["R"]
        for v in ("T", "Td", "WS"):
            z = np.load(out / f"pred_{n}_{v}.npz")
            X, names = bx.design(v, c=c5, b0=b5)
            g = models[(n, v, "G1")]
            X = X[te]
            pr = g.predict(X.reshape(-1, X.shape[-1])).reshape(X.shape[:-1])
            fields = {
                "HRRR raw (3 km)": z["fine"].astype(np.float32),
                "blurred HRRR, bilinear": z["b0"].astype(np.float32),
                "blurred HRRR + physics": z["P1"].astype(np.float32),
                "blurred HRRR + learned": z["G1"].astype(np.float32),
                "ERA5 bilinear (31 km)": e_fine[v][te],
                "ERA5 27 km blocks, bilinear": b5[v][te],
                "ERA5 + physics": bx.physics(v, b0=b5)[te],
                "ERA5 + learned": b5[v][te] + pr,
            }
            obs_all = []
            for _, r in s.iterrows():
                d = F.isd_year(r.isd, cache).set_index("time")
                col = OBS[v]
                o = d[col].reindex(tt).values.astype(float) if len(d) else np.full(len(tt), np.nan)
                if v in ("T", "Td"):
                    o = o + 273.15
                obs_all.append(o)
            obs = np.stack(obs_all, 1)  # (t, n)
            for name, f in fields.items():
                p = at(f, fi, fj)
                if v == "WS":
                    p = np.maximum(p, 0)
                for k, (_, r) in enumerate(s.iterrows()):
                    m = np.isfinite(obs[:, k]) & np.isfinite(p[:, k])
                    if m.sum() < 0.5 * len(tt):
                        continue
                    rows.append(dict(box=n, var=v, station=r.ICAO, elev=r.ELEV, source=name, n=int(m.sum()),
                                     mae=float(np.mean(np.abs(p[m, k] - obs[m, k]))),
                                     bias=float(np.mean(p[m, k] - obs[m, k]))))
        print(n, "stations", len(s), flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(out / "stations_mae.csv", index=False)
    # keep only stations scored by every source for that var
    full = df.groupby(["box", "var", "station"]).source.transform("nunique") == df.source.nunique()
    df = df[full]
    z = df.groupby(["var", "box", "source"]).mae.mean().unstack("source")
    z.to_csv(out / "stations_zone.csv")
    print(z.round(3).to_string())


if __name__ == "__main__":
    run(Path(sys.argv[1]), Path(sys.argv[2]))

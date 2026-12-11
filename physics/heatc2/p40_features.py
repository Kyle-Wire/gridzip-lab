"""Protocol 40: site features around each street sensor from open rasters (read once per network).
ESA WorldCover 2021 v200 10 m (CC BY 4.0) and Copernicus DEM GLO-30 (free incl. commercial use), both from their
public AWS buckets.   python physics/heatc2/p40_features.py <rescore dir> <out parquet>"""
import math, sys
from pathlib import Path
import numpy as np, pandas as pd, rasterio
from rasterio.windows import from_bounds
R = Path(sys.argv[1]); OUT = Path(sys.argv[2])
WC = "/vsicurl/https://esa-worldcover.s3.eu-central-1.amazonaws.com/v200/2021/map/ESA_WorldCover_10m_2021_v200_{t}_Map.tif"
DEM = "/vsicurl/https://copernicus-dem-30m.s3.amazonaws.com/Copernicus_DSM_COG_10_{t}_00_DEM/Copernicus_DSM_COG_10_{t}_00_DEM.tif"


def wc_tile(la, lo):
    a, o = 3 * math.floor(la / 3), 3 * math.floor(lo / 3)
    return f"{'N' if a >= 0 else 'S'}{abs(a):02d}{'E' if o >= 0 else 'W'}{abs(o):03d}"


def dem_tile(la, lo):
    a, o = math.floor(la), math.floor(lo)
    return f"{'N' if a >= 0 else 'S'}{abs(a):02d}_00_{'E' if o >= 0 else 'W'}{abs(o):03d}"


def read(path, bounds):
    with rasterio.open(path) as src:
        w = from_bounds(*bounds, transform=src.transform)
        a = src.read(1, window=w, boundless=True, fill_value=0); t = src.window_transform(w)
    return a, t


def sites():
    for f in sorted((R / "obs").glob("*_sites.csv")):
        s = pd.read_csv(f, dtype={"site": str}); s["city"] = f.name.replace("_sites.csv", ""); yield s[["city", "site", "lat", "lon"]]
    h = pd.read_csv(R / "hyperlocal.csv", usecols=["Sensor.ID", "Latitude", "Longitude", "Year"]).drop_duplicates(["Sensor.ID", "Year"])
    for yr in (2018, 2019):
        x = h[h.Year == yr].rename(columns={"Sensor.ID": "site", "Latitude": "lat", "Longitude": "lon"}); x["city"] = f"NYC{yr}"
        yield x[["city", "site", "lat", "lon"]].astype({"site": str})


def groups():
    for S in sites():
        S = S.assign(_t=[wc_tile(la, lo) for la, lo in zip(S.lat, S.lon)])
        for _, g in S.groupby("_t"): yield g


rows = []
for S in groups():
    pad = 0.015
    b = (S.lon.min() - pad, S.lat.min() - pad, S.lon.max() + pad, S.lat.max() + pad)
    tiles = {wc_tile(la, lo) for la, lo in zip(S.lat, S.lon)}
    assert len(tiles) == 1, (S.city.iloc[0], tiles)
    wc, t = read(WC.format(t=tiles.pop()), b)
    dtiles = {dem_tile(la, lo) for la, lo in zip(S.lat, S.lon)}
    dem = {}
    for dt in dtiles: dem[dt] = read(DEM.format(t=dt), b)
    lat0 = S.lat.mean(); mx = abs(t.a) * 111320 * math.cos(math.radians(lat0)); my = abs(t.e) * 110540
    for _, r in S.iterrows():
        c, rr = ~t * (r.lon, r.lat); c, rr = int(c), int(rr)
        f = dict(city=r.city, site=r.site, lat=r.lat, lon=r.lon)
        R1 = int(1000 / my) + 1
        sub = wc[max(rr - R1, 0): rr + R1 + 1, max(c - R1, 0): c + R1 + 1]
        yy, xx = np.mgrid[0:sub.shape[0], 0:sub.shape[1]]
        dist = np.hypot((yy - min(rr, R1)) * my, (xx - min(c, R1)) * mx)
        for rad in (50, 100, 250):
            m = dist <= rad; v = sub[m]
            f[f"tree{rad}"] = float(np.mean(v == 10)); f[f"built{rad}"] = float(np.mean(v == 50))
            f[f"low{rad}"] = float(np.mean(np.isin(v, (20, 30, 40)))); f[f"water{rad}"] = float(np.mean(np.isin(v, (80, 90))))
        w = np.isin(sub, (80, 90)); f["water_dist"] = float(dist[w].min()) if w.any() else 1000.0
        a, dt_ = dem[dem_tile(r.lat, r.lon)]; dc, dr = ~dt_ * (r.lon, r.lat); f["elev"] = float(a[int(dr), int(dc)])
        rows.append(f)
    print(S.city.iloc[0], len(S), flush=True)
F = pd.DataFrame(rows); F["elev_rel"] = F.elev - F.groupby("city").elev.transform("median")
F.to_parquet(OUT); print(F.describe().T[["mean", "min", "max"]].round(3))

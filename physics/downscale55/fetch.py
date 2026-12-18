"""Protocol 55D fetcher: HRRR 3 km fields, static map, ASOS and ERA5 for three boxes (written fresh for gridzip-lab).

Sources (opened 18 Dec 2026, all AWS Open Data, anonymous HTTPS):
- HRRR Zarr by the University of Utah (https://hrrrzarr.s3.amazonaws.com), from NOAA HRRR GRIB2 (public domain).
  Analysis ``sfc/<d>/<d>_<HH>z_anl.zarr/<level>/<VAR>/<level>/<VAR>/<cy>.<cx>``, 150 x 150 chunks, blosc.
  1 h rain ``sfc/<d>/<d>_00z_fcst.zarr/surface/APCP_1hr_acc_fcst/...`` chunks (48, 150, 150).
  Grid: Lambert conformal, standard parallel 38.5, centre lon -97.5, sphere 6371229 m, 3 km, point (0, 0) at
  21.138123 N, 122.719528 W, shape 1059 x 1799 (HRRR grid definition, NOAA EMC).
- ISD global hourly (https://noaa-global-hourly-pds.s3.amazonaws.com/<year>/<id>.csv), station list
  https://noaa-isd-pds.s3.amazonaws.com/isd-history.csv (NOAA NCEI, public domain). Field layout: ISD format document.
- ERA5 hourly single levels, NSF NCAR RDA ds633.0 copy (https://nsf-ncar-era5.s3.amazonaws.com), Copernicus licence:
  "Contains modified Copernicus Climate Change Service information".

Usage: python physics/downscale55/fetch.py <cache_dir>
"""
from __future__ import annotations

import concurrent.futures as cf
import io
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import pyproj
import requests
from numcodecs import Blosc

BOXES = {  # lat0, lat1, lon0, lon1
    "ne": (38.6, 41.6, -76.4, -72.7),
    "app": (40.0, 42.5, -79.5, -76.4),
    "co": (38.5, 41.0, -106.9, -103.6),
}
BLOCK = 9
HOURS = (0, 6, 12, 18)
CH = 150
HZ = "https://hrrrzarr.s3.amazonaws.com/sfc/{d}/{d}_{h:02d}z_{kind}.zarr/{lev}/{var}/{lev}/{var}/{key}"
ANL_VARS = {"TMP": "2m_above_ground", "DPT": "2m_above_ground", "UGRD": "10m_above_ground",
            "VGRD": "10m_above_ground"}
STATIC_VARS = {"HGT": "surface", "LAND": "surface", "SFCR": "surface", "VEG": "surface"}
# pin A (WindSim NEARGROUND-PLAN) TEST stations: spent, never read here
SPENT = {"KLOM", "KPNE", "KDYL", "KACY", "KVAY", "KTTN", "KLDJ", "KBLM", "KMMU", "KFRG"}
PROJ = pyproj.Proj(proj="lcc", lat_1=38.5, lat_2=38.5, lat_0=38.5, lon_0=-97.5, a=6371229, b=6371229)
X0, Y0 = PROJ(-122.719528, 21.138123)


def days():
    return [d for d in pd.date_range("2025-01-01", "2025-12-31") if d.dayofyear % 8 == 0]


def ij(lat, lon):
    x, y = PROJ(np.asarray(lon, float), np.asarray(lat, float))
    return (np.asarray(y) - Y0) / 3000.0, (np.asarray(x) - X0) / 3000.0


def latlon(i, j):
    lon, lat = PROJ(X0 + np.asarray(j) * 3000.0, Y0 + np.asarray(i) * 3000.0, inverse=True)
    return lat, lon


def window(box):
    """Row/col window inside the box corners, trimmed to whole 9 x 9 blocks."""
    la0, la1, lo0, lo1 = box
    ii, jj = ij([la0, la0, la1, la1], [lo0, lo1, lo0, lo1])
    r0, c0 = int(np.ceil(ii.min())), int(np.ceil(jj.min()))
    nr = (int(np.floor(ii.max())) - r0) // BLOCK * BLOCK
    nc = (int(np.floor(jj.max())) - c0) // BLOCK * BLOCK
    return r0, r0 + nr, c0, c0 + nc


_S = requests.Session()
_S.mount("https://", requests.adapters.HTTPAdapter(pool_connections=48, pool_maxsize=48))


def get(url, tries=5):
    for k in range(tries):
        try:
            r = _S.get(url, timeout=60)
            if r.status_code in (403, 404):
                return None
            r.raise_for_status()
            return r.content
        except requests.RequestException:
            if k == tries - 1:
                raise
            time.sleep(2 ** k)


def decode(raw, shape):
    buf = Blosc().decode(raw)
    n = int(np.prod(shape))
    dt = "<f2" if len(buf) == 2 * n else "<f4"
    return np.frombuffer(buf, dtype=dt).reshape(shape).astype(np.float32)


def read_window(url_fn, win, lead=None):
    """Assemble the window from 150 x 150 chunks; url_fn(cy, cx) -> url. lead = leading chunk length (fcst)."""
    r0, r1, c0, c1 = win
    cys = range(r0 // CH, (r1 - 1) // CH + 1)
    cxs = range(c0 // CH, (c1 - 1) // CH + 1)
    shape = (lead, CH, CH) if lead else (CH, CH)
    full = np.full(((lead,) if lead else ()) + (len(cys) * CH, len(cxs) * CH), np.nan, np.float32)
    for a, cy in enumerate(cys):
        for b, cx in enumerate(cxs):
            raw = get(url_fn(cy, cx))
            if raw is None:
                return None
            full[..., a * CH:(a + 1) * CH, b * CH:(b + 1) * CH] = decode(raw, shape)
    ro, co = cys[0] * CH, cxs[0] * CH
    return full[..., r0 - ro:r1 - ro, c0 - co:c1 - co]


def anl_hour(d, h, var, lev, win, kind="anl"):
    ds = d.strftime("%Y%m%d")
    return read_window(lambda cy, cx: HZ.format(d=ds, h=h, kind=kind, lev=lev, var=var, key=f"{cy}.{cx}"), win)


def rain_day(d, win):
    ds = d.strftime("%Y%m%d")
    v = "APCP_1hr_acc_fcst"
    a = read_window(lambda cy, cx: HZ.format(d=ds, h=0, kind="fcst", lev="surface", var=v, key=f"0.{cy}.{cx}"),
                    win, lead=48)
    return None if a is None else a[:24]  # f01..f24 (forecast_period index 0 = 1 h)


def fetch_hrrr(cache: Path):
    out = cache / "hrrr"
    out.mkdir(parents=True, exist_ok=True)
    ds = days()
    for name, box in BOXES.items():
        path = out / f"{name}.npz"
        if path.exists():
            continue
        win = window(box)
        jobs = [(d, h, v) for d in ds for h in HOURS for v in ANL_VARS]
        with cf.ThreadPoolExecutor(32) as ex:
            res = list(ex.map(lambda j: anl_hour(j[0], j[1], j[2], ANL_VARS[j[2]], win), jobs))
            rain = list(ex.map(lambda d: rain_day(d, win), ds))
            stat = {v: [anl_hour(pd.Timestamp(s), 18, v, lev, win) for s in ("2025-01-15", "2025-07-15")]
                    for v, lev in STATIC_VARS.items()}
        shp = (win[1] - win[0], win[3] - win[2])
        nan = np.full(shp, np.nan, np.float32)
        cube = {v: [] for v in ANL_VARS}
        for (d, h, v), a in zip(jobs, res):
            cube[v].append(nan if a is None else a)
        times = np.array([pd.Timestamp(d.date()).value + h * 3_600_000_000_000 for d in ds for h in HOURS])
        rr = np.stack([np.full((24,) + shp, np.nan, np.float32) if r is None else r for r in rain])
        rtimes = np.array([pd.Timestamp(d.date()).value + (k + 1) * 3_600_000_000_000 for d in ds for k in range(24)])
        np.savez_compressed(path, win=np.array(win), times=times, rain_times=rtimes,
                            rain=rr.reshape((-1,) + shp).astype(np.float16),
                            **{v: np.stack(cube[v]).astype(np.float32) for v in ANL_VARS},
                            **{f"S_{v}": np.nanmean(np.stack(a), 0) if v != "HGT" and v != "LAND" else a[0]
                               for v, a in stat.items()})
        print(name, win, "missing anl", sum(a is None for a in res), "missing rain days", sum(r is None for r in rain),
              flush=True)


# ------------------------------------------------------------------------------------------------ stations
def station_list(cache: Path):
    path = cache / "isd-history.csv"
    if not path.exists():
        path.write_bytes(get("https://noaa-isd-pds.s3.amazonaws.com/isd-history.csv"))
    h = pd.read_csv(path, dtype=str)
    h = h[h["CTRY"].eq("US") & h["ICAO"].fillna("").str.match(r"^K[A-Z0-9]{3}$")]
    h = h[h["END"].astype(int) >= 20250801]
    h["LAT"], h["LON"], h["ELEV"] = h["LAT"].astype(float), h["LON"].astype(float), h["ELEV(M)"].astype(float)
    h = h[~h["ICAO"].isin(SPENT)]
    rows = []
    for name, (la0, la1, lo0, lo1) in BOXES.items():
        s = h[h.LAT.between(la0, la1) & h.LON.between(lo0, lo1)].copy()
        s["box"] = name
        rows.append(s)
    s = pd.concat(rows).drop_duplicates("ICAO")
    s["isd"] = s["USAF"] + s["WBAN"]
    return s[["ICAO", "isd", "box", "LAT", "LON", "ELEV", "STATION NAME"]].reset_index(drop=True)


def _num(x, scale, missing):
    v = pd.to_numeric(x, errors="coerce")
    return np.where(v == missing, np.nan, v / scale)


def isd_year(isd_id, cache: Path):
    path = cache / "isd" / f"{isd_id}.parquet"
    if path.exists():
        return pd.read_parquet(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    raw = get(f"https://noaa-global-hourly-pds.s3.amazonaws.com/2025/{isd_id}.csv")
    cols = ["time", "t", "td", "ws"]
    if raw is None:
        df = pd.DataFrame(columns=cols)
        df.to_parquet(path)
        return df
    df = pd.read_csv(io.BytesIO(raw), dtype=str,
                     usecols=lambda c: c in ("DATE", "REPORT_TYPE", "TMP", "DEW", "WND"))
    df = df[df["REPORT_TYPE"].fillna("").str.strip().eq("FM-15")]
    t = df["TMP"].str.split(",", expand=True)
    dw = df["DEW"].str.split(",", expand=True)
    w = df["WND"].str.split(",", expand=True)
    ok = lambda q: q.isin(["1", "5", "9", "A", "C", "I", "M", "P", "R", "U"])  # drop 2, 3, 6, 7 (suspect/erroneous)
    out = pd.DataFrame({
        "time": pd.to_datetime(df["DATE"], utc=True),
        "t": np.where(ok(t[1]), _num(t[0], 10, 9999), np.nan),
        "td": np.where(ok(dw[1]), _num(dw[0], 10, 9999), np.nan),
        "ws": np.where(ok(w[4]), _num(w[3], 10, 9999), np.nan),
    })
    hr = out["time"].dt.round("h")
    out["lag"] = (out["time"] - hr).abs()
    out["time"] = hr
    out = out[out["lag"] <= pd.Timedelta("15min")].sort_values("lag").drop_duplicates("time")
    out = out[cols].sort_values("time").reset_index(drop=True)
    out.to_parquet(path)
    return out


def fetch_stations(cache: Path):
    st = station_list(cache)
    st.to_csv(cache / "stations.csv", index=False)
    with cf.ThreadPoolExecutor(16) as ex:
        list(ex.map(lambda i: isd_year(i, cache), st["isd"]))
    print("stations", st.groupby("box").size().to_dict(), flush=True)


# ------------------------------------------------------------------------------------------------ ERA5
ERA5 = ("https://nsf-ncar-era5.s3.amazonaws.com/e5.oper.an.sfc/{ym}/e5.oper.an.sfc.128_{code}.ll025sc."
        "{ym}0100_{ym}{last:02d}23.nc")
ERA5_CODES = {"t2m": ("167_2t", "VAR_2T"), "d2m": ("168_2d", "VAR_2D"), "u10": ("165_10u", "VAR_10U"),
              "v10": ("166_10v", "VAR_10V")}


def fetch_era5(cache: Path):
    """Box crops of ERA5 at the protocol's days and hours (whole month files are range-read through h5py)."""
    import fsspec
    import h5py

    out = cache / "era5.npz"
    if out.exists():
        return
    ds = days()
    want = pd.DatetimeIndex([pd.Timestamp(d.date()) + pd.Timedelta(hours=h) for d in ds for h in HOURS])
    lat0, lat1 = min(b[0] for b in BOXES.values()) - 1.5, max(b[1] for b in BOXES.values()) + 1.5
    lon0, lon1 = min(b[2] for b in BOXES.values()) - 1.5, max(b[3] for b in BOXES.values()) + 1.5
    res = {}

    def one(args):
        var, ym = args
        code, key = ERA5_CODES[var]
        y, m = int(ym[:4]), int(ym[4:])
        last = pd.Period(f"{y}-{m:02d}").days_in_month
        url = ERA5.format(ym=ym, code=code, last=last)
        with fsspec.open(url, "rb", block_size=4 * 2 ** 20) as f, h5py.File(f, "r") as h:
            lat, lon = h["latitude"][:], h["longitude"][:]
            t0 = pd.Timestamp(f"{y}-{m:02d}-01")
            hrs = [(t - t0) // pd.Timedelta("1h") for t in want if t.year == y and t.month == m]
            li = np.where((lat >= lat0) & (lat <= lat1))[0]
            lj = np.where((lon >= lon0 % 360) & (lon <= lon1 % 360))[0]
            arr = h[key][hrs, li.min():li.max() + 1, lj.min():lj.max() + 1]
        return var, ym, [t for t in want if t.year == y and t.month == m], arr, lat[li], lon[lj] - 360.0

    jobs = [(v, f"2025{m:02d}") for v in ERA5_CODES for m in range(1, 13)]
    with cf.ThreadPoolExecutor(8) as ex:
        for var, ym, ts, arr, la, lo in ex.map(one, jobs):
            res.setdefault(var, {})[ym] = (ts, arr, la, lo)
    lat, lon = res["t2m"]["202501"][2], res["t2m"]["202501"][3]
    times = sum((res["t2m"][f"2025{m:02d}"][0] for m in range(1, 13)), [])
    np.savez_compressed(out, lat=lat, lon=lon, times=np.array([t.value for t in times]),
                        **{v: np.concatenate([res[v][f"2025{m:02d}"][1] for m in range(1, 13)]).astype(np.float32)
                           for v in ERA5_CODES})
    print("era5", len(times), "hours", flush=True)


if __name__ == "__main__":
    cache = Path(sys.argv[1])
    cache.mkdir(parents=True, exist_ok=True)
    what = sys.argv[2:] or ["hrrr", "stations", "era5"]
    if "stations" in what:
        fetch_stations(cache)
    if "hrrr" in what:
        fetch_hrrr(cache)
    if "era5" in what:
        fetch_era5(cache)

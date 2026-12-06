"""Protocol 27: HeatSim 0.7.0 cycle-1 triage on spent street networks (R1 street level/timing, R2 station stand-in).

    python physics/heatc1/p27_triage.py <rescore dir> <forcing dir> <out dir>
<rescore dir> holds phys_all_passing/, obs/ (floor ingest, for reference), obs_centered/ (centred window, CSV) and
hyperlocal.csv, as on THE-COW (~/.cache/heatsim_rescore). <forcing dir> holds HeatSim's cds_*.parquet forcing cache.
Level as validation/hybrid/abs_eval.py: hourly median of (ISD - open-site node). Writes p27.json, p27_rows.parquet.
"""
import glob, json, sys
from pathlib import Path
import numpy as np, pandas as pd, xarray as xr
from physlib import engine as E, guards as Gd
from physlib.terms import HEAT_C1

R, FD, out = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3]); out.mkdir(parents=True, exist_ok=True)
P = R / "phys_all_passing"


def forcing(lat, lon, year):
    f = [p for p in glob.glob(f"{FD}/cds_{lat:.3f}_{lon:.3f}_{year}-*.parquet")]
    return pd.read_parquet(sorted(f)[0])


def frames():
    for nc in sorted(glob.glob(f"{P}/*.nc")):
        ds = xr.open_dataset(nc); city = ds.attrs["city"]
        try: isd = pd.read_parquet(nc.replace(".nc", "_isd.parquet"))
        except FileNotFoundError: continue
        m = ds.air_temperature.to_pandas(); mo = ds.open_site_temperature_unanchored.to_pandas()
        sids = [c[4:] for c in m.columns if str(c).startswith("ISD_")]
        io = isd.pivot_table(index="time", columns="sid", values="T")[[s for s in sids if s in set(isd.sid)]].reindex(m.index)
        om = mo[["ISD_" + s for s in io.columns]].set_axis(io.columns, axis=1)
        oc = pd.read_csv(R / "obs_centered" / f"{city}.csv", parse_dates=["time"], dtype={"site": str})
        O = oc[oc.time.isin(m.index)].pivot_table(index="time", columns="site", values="T")
        cols = [c for c in O.columns if c in m.columns]
        yield city, float(ds.attrs["lat"]), float(ds.attrs["lon"]), m.index[0].year, m[cols], O[cols], io, om
    hl = pd.read_csv(R / "hyperlocal.csv"); hl.columns = ["sid", "tf", "day", "hour", "lat", "lon", "year", "mount", "boro", "nta"]
    hl["T"] = (hl.tf - 32) / 1.8; hl = hl[(hl["T"] > 0) & (hl["T"] < 50)]
    hl["time"] = pd.to_datetime(hl.day, format="%m/%d/%Y") + pd.to_timedelta(hl.hour + 4, unit="h")
    for yr in (2018, 2019):
        ds = xr.open_dataset(P / "nyc" / f"nyc_{yr}.nc"); m = ds.air_temperature.to_pandas(); mo = ds.open_site_temperature_unanchored.to_pandas()
        isd = pd.read_parquet(P / "nyc" / f"nyc_{yr}_isd.parquet"); io = isd.pivot_table(index="time", columns="sid", values="T")
        io = io[[c for c in io.columns if "ISD_" + c in mo.columns]].reindex(m.index); om = mo[["ISD_" + c for c in io.columns]].set_axis(io.columns, axis=1)
        h = hl[hl.year == yr]; O = h[h.time.isin(m.index)].pivot_table(index="time", columns="sid", values="T")
        cols = [c for c in O.columns if c in m.columns]
        mm = (m[cols] + m[cols].shift(-1)) / 2          # NYC: hour-start means, so the model at the half hour
        yield f"NYC{yr}", 40.705, -73.96, yr, mm, O[cols], io, om


rows = []
for city, la, lo, yr, M, O, io, om in frames():
    f = forcing(la, lo, yr); idx = M.index
    off = (io - om).median(axis=1)
    err = M.add(off, axis=0).sub(O.reindex(idx)).mean(axis=1)            # network-mean street error, K
    Ob = O.reindex(idx).mean(axis=1)
    T = (f["T"] - 273.15).reindex(idx); S = f["S"].reindex(idx)
    hl = ((idx.hour + lo / 15.0) % 24).values
    night = (S.values < 1).astype(float)
    tss = np.zeros(len(idx)); c = 99.0
    for i in range(len(idx)):
        c = c + 1 if night[i] else 0.0; tss[i] = c
    d = pd.DataFrame(dict(city=city, time=idx, hl=hl, y1=err.values, y2=(om.median(axis=1) - io.median(axis=1)).values,
                          op=(om.median(axis=1) - io.median(axis=1) - (T - io.median(axis=1))).values,   # node minus ERA5 at stations
                          S=S.values, dS=((f["S"].shift(-1) - f["S"].shift(1)) / 2).reindex(idx).values,
                          U=np.maximum(f["U"].reindex(idx).values, 0.5), dT=((Ob.shift(-1) - Ob.shift(1)) / 2).values,
                          eve=night * np.exp(-np.where(tss > 24, 99, tss) / 3.0), night=night,
                          hbl=np.maximum(f["hbl"].reindex(idx).values, 50.0), cloud=f["cloud"].reindex(idx).values,
                          qf=0.35 * np.cos(2 * np.pi * (hl - 15) / 24), era5_err=(T - io.median(axis=1)).values))
    rows.append(d)
D = pd.concat(rows).dropna().reset_index(drop=True); D.to_parquet(out / "p27_rows.parquet")
nets = D.city.values
folds = [(f"leave out {n}", np.where(nets != n)[0], np.where(nets == n)[0]) for n in sorted(set(nets))]
G = E.Grid(0.05, -15.0, 15.0)
ctx = {k: D[k].values.astype(float) for k in ("op", "S", "dS", "U", "dT", "eve", "night", "hbl", "cloud", "qf", "hl")}
summary = {"n": int(len(D)), "networks": sorted(set(nets))}
for read in ("y1", "y2"):
    y = D[read].values - D.groupby("city")[read].transform("mean").values   # each network's mean level removed (station siting)
    lib = [t for t in HEAT_C1 if not (read == "y2" and t.name in ("operator", "timing"))]   # R2: op is y2 minus ERA5 error; dT is street
    res = Gd.analyse(lib, ctx, y, G, grammar=False, robust=True, folds=folds, bootstrap_B=0, null_N=0, neighbour=False,
                     name=f"HeatSim 0.7.0 cycle 1 triage {read}")
    w = res["winner"]; names = w["terms"]
    built = E.assemble(lib, ctx, len(y))
    cols = [];
    for b in built:
        if b.name in names:
            v = b.cols if b.fn is None else b.fn(b.grid[len(b.grid) // 2])
            cols.append(np.asarray(v, float).reshape(len(y), -1))
    X = np.column_stack(cols) if cols else np.zeros((len(y), 0)); X = X - X.mean(0)
    beta = np.linalg.lstsq(X, y, rcond=None)[0] if cols else []
    sd_after = float(np.std(y - X @ beta)) if cols else float(np.std(y))
    summary[read] = dict(sd_K=float(np.std(y)), winner=names, coef=np.round(beta, 4).tolist(), sd_after_K=sd_after,
                         bits_per_reading=w.get("bits_saved_per_reading"), transfers=res["transfers"],
                         holdout=[{k: h[k] for k in h if k in ("fold", "transfers", "bits_saved_per_reading")} for h in res["holdout"]],
                         ranked=res["ranked"][:12])
    print(read, "sd", round(float(np.std(y)), 3), "->", round(sd_after, 3), names, np.round(beta, 3), "transfers", res["transfers"], flush=True)
summary["by_hour"] = D.groupby(D.hl.astype(int))[["y1", "y2", "op", "era5_err"]].mean().round(3).to_dict()
(out / "p27.json").write_text(json.dumps(summary, indent=1, default=str))

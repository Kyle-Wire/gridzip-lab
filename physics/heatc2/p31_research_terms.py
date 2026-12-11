"""Protocol 31: research terms (literature) against HeatSim 0.7.0 street-air error, on protocol 27's spent set.

    python physics/heatc2/p31_research_terms.py <rescore dir> <forcing dir> <out dir>
<rescore dir> holds phys_all_passing/ (with nyc/), obs_centered/ and hyperlocal.csv (THE-COW ~/.cache/heatsim_rescore).
<forcing dir> holds HeatSim's cds_*.parquet AND cds_lw_*.parquet (ERA5 downward longwave, swing study 5).
Rows are built exactly as physics/heatc1/p27_triage.py builds them, plus the extra context the new terms read.
Writes p31.json and p31_rows.parquet / p31_days.parquet.
"""
import glob, json, sys
from pathlib import Path
import numpy as np, pandas as pd, xarray as xr
from physlib import engine as E, guards as Gd
from physlib.terms import HEAT_C1, HEAT_C2

R, FD, out = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3]); out.mkdir(parents=True, exist_ok=True)
P = R / "phys_all_passing"
SIG = 5.670374419e-8


def forcing(lat, lon, year):
    f = sorted(glob.glob(f"{FD}/cds_{lat:.3f}_{lon:.3f}_{year}-*.parquet"))
    lw = sorted(glob.glob(f"{FD}/cds_lw_{lat:.3f}_{lon:.3f}_{year}-*.parquet"))
    F = pd.read_parquet(f[0])
    F["Ld"] = pd.read_parquet(lw[0])["Ld"].reindex(F.index) if lw else np.nan
    return F


def frames():  # identical selection to p27_triage.frames()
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
        mm = (m[cols] + m[cols].shift(-1)) / 2
        yield f"NYC{yr}", 40.705, -73.96, yr, mm, O[cols], io, om


def sin_elev(idx, lat, lon):
    """Solar elevation sine at the centre of each UTC hour (NOAA low-precision formulas)."""
    t = idx + pd.Timedelta(minutes=30)
    doy = t.dayofyear.values; hr = t.hour.values + t.minute.values / 60
    g = 2 * np.pi / 365 * (doy - 1 + (hr - 12) / 24)
    dec = 0.006918 - 0.399912 * np.cos(g) + 0.070257 * np.sin(g) - 0.006758 * np.cos(2 * g) + 0.000907 * np.sin(2 * g)
    eqt = 229.18 * (0.000075 + 0.001868 * np.cos(g) - 0.032077 * np.sin(g) - 0.014615 * np.cos(2 * g) - 0.040849 * np.sin(2 * g))
    ha = np.radians((hr * 60 + eqt + 4 * lon) / 4 - 180)
    la = np.radians(lat)
    return np.clip(np.sin(la) * np.sin(dec) + np.cos(la) * np.cos(dec) * np.cos(ha), 0, 1)


rows, days = [], []
for city, la, lo, yr, M, O, io, om in frames():
    f = forcing(la, lo, yr); idx = M.index
    off = (io - om).median(axis=1)
    Ma = M.add(off, axis=0); Oa = O.reindex(idx)
    err = Ma.sub(Oa).mean(axis=1)
    Ob = Oa.mean(axis=1)
    Tk = f["T"].reindex(idx); T = Tk - 273.15; S = f["S"].reindex(idx)
    hl = ((idx.hour + lo / 15.0) % 24).values
    night = (S.values < 1).astype(float)
    tss = np.zeros(len(idx)); c = 99.0
    for i in range(len(idx)):
        c = c + 1 if night[i] else 0.0; tss[i] = c
    # --- protocol 31 context
    q = f["q"].reindex(idx).values; p = f["p"].reindex(idx).values; cl = f["cloud"].reindex(idx).values
    e = q * p / (0.622 + 0.378 * q) / 100.0                                     # hPa
    ld_formula = (cl + (1 - cl) * 1.24 * (e / Tk.values) ** (1 / 7)) * SIG * Tk.values ** 4   # canopy.py, 0.7.0 default
    ldgap = f["Ld"].reindex(idx).values - ld_formula
    es = 6.112 * np.exp(17.67 * T.values / (T.values + 243.5))                  # Bolton 1980, hPa
    vpd = np.maximum(es - e, 0) / 10.0                                         # kPa
    T72 = (f["T"].rolling(72, min_periods=24).mean()).reindex(idx).values
    hw = T72 - f["T30"].reindex(idx).values
    rr = f["rain"] * 3600.0                                                    # mm/h
    t_since = np.zeros(len(f)); c = 999.0
    for i, v in enumerate(rr.values):
        c = 0.0 if v > 0.2 else c + 1; t_since[i] = c
    wet = pd.Series(np.exp(-t_since / 12.0), index=f.index).reindex(idx).values
    loc = idx + pd.to_timedelta(lo / 15.0, unit="h")
    d = pd.DataFrame(dict(city=city, time=idx, hl=hl, y1=err.values,
                          op=(om.median(axis=1) - io.median(axis=1) - (T - io.median(axis=1))).values,
                          S=S.values, dS=((f["S"].shift(-1) - f["S"].shift(1)) / 2).reindex(idx).values,
                          U=np.maximum(f["U"].reindex(idx).values, 0.5), dT=((Ob.shift(-1) - Ob.shift(1)) / 2).values,
                          eve=night * np.exp(-np.where(tss > 24, 99, tss) / 3.0), night=night,
                          hbl=np.maximum(f["hbl"].reindex(idx).values, 50.0), cloud=cl,
                          qf=0.35 * np.cos(2 * np.pi * (hl - 15) / 24),
                          Sdir=f["Sdir"].reindex(idx).values, Sdif=f["Sdif"].reindex(idx).values, ldgap=ldgap,
                          sinb=sin_elev(idx, la, lo), hw=hw, sm=f["sm"].reindex(idx).values, wet=wet, vpd=vpd,
                          wkend=(loc.dayofweek >= 5).astype(float), Tair=T.values))
    rows.append(d)
    # --- R3: daily peak error per network-day (local days with >= 20 h of both)
    day = loc.normalize()
    for dd, ii in pd.Series(np.arange(len(idx)), index=day).groupby(level=0):
        ii = ii.values
        if len(ii) < 20: continue
        mx_m = Ma.iloc[ii].max(); mx_o = Oa.iloc[ii].max(); cnt = Oa.iloc[ii].count()
        ok = cnt >= 20
        if ok.sum() < 3: continue
        dsub = d.iloc[ii]
        days.append(dict(city=city, day=dd, y3=float((mx_m[ok] - mx_o[ok]).mean()), op=dsub.op.mean(), S=dsub.S.mean(),
                         U=dsub.U[dsub.night == 0].mean(), Sdir=dsub.Sdir.mean(), Sdif=dsub.Sdif.mean(),
                         ldgap=dsub.ldgap.mean(), sinb=dsub.sinb.max(), hw=dsub.hw.mean(), sm=dsub.sm.mean(),
                         wet=dsub.wet.max(), vpd=dsub.vpd.max(), wkend=dsub.wkend.iloc[len(ii) // 2],
                         hbl=dsub.hbl.max(), night=0.0, Tmax=dsub.Tair.max()))

D = pd.concat(rows).dropna().reset_index(drop=True); D.to_parquet(out / "p31_rows.parquet")
DD = pd.DataFrame(days).dropna().reset_index(drop=True); DD.to_parquet(out / "p31_days.parquet")
G = E.Grid(0.05, -15.0, 15.0)
P27_WIN = ["operator", "sun", "sun_lag", "shallow_bl", "qf_shape"]


def folds_for(nets):
    return [(f"leave out {n}", np.where(nets != n)[0], np.where(nets == n)[0]) for n in sorted(set(nets))]


def design(lib, ctx, n, names):
    built = E.assemble(lib, ctx, n); cols = []
    for b in built:
        if b.name in names:
            v = b.cols if b.fn is None else b.fn(b.grid[len(b.grid) // 2])
            cols.append(np.asarray(v, float).reshape(n, -1))
    X = np.column_stack(cols) if cols else np.zeros((n, 0)); return X - X.mean(0)


def search(lib, ctx, y, folds, name):
    res = Gd.analyse(lib, ctx, y, G, grammar=False, robust=True, folds=folds, bootstrap_B=0, null_N=0, neighbour=False, name=name)
    w = res["winner"]; names = w["terms"]
    X = design(lib, ctx, len(y), names)
    beta = np.linalg.lstsq(X, y, rcond=None)[0] if X.shape[1] else np.array([])
    sd_after = float(np.std(y - X @ beta)) if X.shape[1] else float(np.std(y))
    print(name, "sd", round(float(np.std(y)), 3), "->", round(sd_after, 3), names, np.round(beta, 4), "transfers", res["transfers"], flush=True)
    return dict(sd_K=float(np.std(y)), winner=names, coef=np.round(beta, 5).tolist(), sd_after_K=sd_after,
                bits_per_reading=w.get("bits_saved_per_reading"), transfers=res["transfers"],
                holdout=[{k: h[k] for k in h if k in ("fold", "transfers", "bits_saved_per_reading")} for h in res["holdout"]],
                ranked=res["ranked"][:15]), X, beta


summary = {"n_hours": int(len(D)), "n_days": int(len(DD)), "networks": sorted(set(D.city))}
KEYS = ("op", "S", "dS", "U", "dT", "eve", "night", "hbl", "cloud", "qf", "hl", "Sdir", "Sdif", "ldgap", "sinb", "hw", "sm", "wet", "vpd", "wkend")
ctx = {k: D[k].values.astype(float) for k in KEYS}
nets = D.city.values; folds = folds_for(nets)
y1 = D.y1.values - D.groupby("city").y1.transform("mean").values
summary["R1_A"], XA, bA = search(HEAT_C1 + HEAT_C2, ctx, y1, folds, "R1 A (p27 + new)")
# B: remove protocol 27's R1 winner (global fit), search new terms only
X27 = design(HEAT_C1, ctx, len(y1), P27_WIN); b27 = np.linalg.lstsq(X27, y1, rcond=None)[0]
r1 = y1 - X27 @ b27
summary["R1_B"], XB, bB = search(HEAT_C2, ctx, r1, folds, "R1 B (new on p27 residual)")
summary["R1_B"]["p27_coef"] = np.round(b27, 5).tolist()
# single-term table: each new term alone on the p27 residual (bits and transfers), for the chart
single = {}
for t in HEAT_C2:
    try:
        rs = Gd.analyse([t], ctx, r1, G, grammar=False, robust=True, folds=folds, bootstrap_B=0, null_N=0, neighbour=False, name=t.name)
        Xs = design([t], ctx, len(r1), [t.name]); bs = np.linalg.lstsq(Xs, r1, rcond=None)[0]
        single[t.name] = dict(bits=rs["winner"].get("bits_saved_per_reading"), in_winner=t.name in rs["winner"]["terms"],
                              transfers=rs["transfers"], sd_after=float(np.std(r1 - Xs @ bs)), coef=np.round(bs, 5).tolist())
    except Exception as ex:  # noqa: BLE001
        single[t.name] = dict(error=str(ex))
summary["R1_single"] = single
# R3: daily peak
c3 = {k: DD[k].values.astype(float) for k in ("op", "S", "U", "Sdir", "Sdif", "ldgap", "sinb", "hw", "sm", "wet", "vpd", "wkend", "hbl", "night")}
y3 = DD.y3.values - DD.groupby("city").y3.transform("mean").values
lib3 = [t for t in HEAT_C1 if t.name in ("operator", "sun", "calm", "sensor_rad")] + [t for t in HEAT_C2 if t.name != "ld_gap_night"]
summary["R3"], X3, b3 = search(lib3, c3, y3, folds_for(DD.city.values), "R3 daily peak")
# hour-of-day means for the chart (local hour): raw y1, after p27, after p27 + R1 B
D["r_raw"] = y1; D["r_p27"] = r1; D["r_p31"] = r1 - (XB @ bB if XB.shape[1] else 0)
bh = D.groupby(D.hl.astype(int))[["r_raw", "r_p27", "r_p31", "ldgap", "S"]].agg(["mean", "std"]).round(4)
bh.columns = [f"{a}_{b}" for a, b in bh.columns]; summary["by_hour"] = bh.to_dict()
D[["city", "time", "hl", "r_raw", "r_p27", "r_p31", "S", "U", "ldgap", "night"]].to_parquet(out / "p31_resid.parquet")
(out / "p31.json").write_text(json.dumps(summary, indent=1, default=str))

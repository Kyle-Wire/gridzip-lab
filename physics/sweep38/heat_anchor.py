"""Distance-weighted anchor on Melbourne afternoons (rule: PROTOCOL-38C A13, pushed first). night04 run, exam set (spent).
python -m physics.sweep38.heat_anchor -> results/physics/sweep38/heat_anchor.json"""
import json, pathlib
import numpy as np, pandas as pd, xarray as xr

D = "/mnt/user-data/uploads/heatsim_rescore/test_h3/work/"; OUT = pathlib.Path(__file__).resolve().parents[2] / "results/physics/sweep38/heat_anchor.json"; L_KM = 5.0
r = lambda v: float(np.sqrt(np.nanmean(np.asarray(v, float) ** 2)))
def km(la1, lo1, la2, lo2): return 111.2 * np.hypot(la1 - la2, (lo1 - lo2) * np.cos(np.radians((la1 + la2) / 2)))
def wmedian(v, w):
    ok = ~np.isnan(v)
    if not ok.any(): return np.nan
    v, w = v[ok], w[ok]; i = np.argsort(v); c = np.cumsum(w[i]) / w.sum(); return float(v[i][np.searchsorted(c, 0.5)])

if __name__ == "__main__":
    ds = xr.open_dataset(D + "night04/Melbourne_2024.nc"); mo = ds.open_site_temperature_unanchored.to_pandas(); st = pd.read_csv(D + "night04/Melbourne_2024_isd_stations.csv", dtype=str).astype({"lat": float, "lon": float})
    isd = pd.read_parquet(D + "night04/Melbourne_2024_isd.parquet"); isd["sid"] = isd.sid.astype(str); io = isd.pivot_table(index="time", columns="sid", values="T").reindex(mo.index); inc = io - mo[["ISD_" + s for s in io.columns]].set_axis(io.columns, axis=1)
    # (1) merge stations within 1 km
    grp = {}; 
    for _, a in st.iterrows():
        for k in grp:
            if km(a.lat, a.lon, grp[k][0], grp[k][1]) < 1.0: grp[k][2].append(a.sid); break
        else: grp[a["name"]] = [a.lat, a.lon, [a.sid]]
    M = pd.DataFrame({k: inc[v[2]].mean(axis=1) for k, v in grp.items()}); pos = {k: (v[0], v[1]) for k, v in grp.items()}
    a = pd.read_parquet(D + "afternoon_night04.parquet").dropna(subset=["e"]); a["on"] = (a.wdir >= 135) & (a.wdir <= 270)
    sp = None
    try: sp = {s: (float(ds.lat.sel(site=s)), float(ds.lon.sel(site=s))) for s in a.site.unique()}
    except Exception: pass
    if sp is None: c = (float(ds.attrs["lat"]), float(ds.attrs["lon"])); sp = {s: c for s in a.site.unique()}; print("no sensor positions in the run file: distances taken from the network centre")
    R = dict(stations={k: dict(lat=p[0], lon=p[1], ids=grp[k][2]) for k, p in pos.items()}, sensors={}); new = np.empty(len(a)); Mv = M.reindex(a.time.unique())
    for s, x in a.groupby("site"):
        w = np.array([np.exp(-km(sp[s][0], sp[s][1], *pos[k]) / L_KM) for k in M.columns]); lv = pd.Series([wmedian(v, w) for v in Mv.values], index=Mv.index); new[a.index.get_indexer(x.index)] = (x.e - x.level + lv.reindex(x.time).values).values
        R["sensors"][s] = dict(weights=dict(zip(M.columns, np.round(w / w.sum(), 2))))
    a["new"] = new; ok = a.new.notna()
    R.update(n=int(ok.sum()), rmse=r(a.e[ok]), rmse_new=r(a.new[ok]), bias=float(a.e[ok].mean()), bias_new=float(a.new[ok].mean()), onshore=(float(a.e[ok & a.on].mean()), float(a.new[ok & a.on].mean())), offshore=(float(a.e[ok & ~a.on].mean()), float(a.new[ok & ~a.on].mean())),
             by_sensor={s: (r(x.e), r(x.new)) for s, x in a[ok].groupby("site")})
    print("weights", next(iter(R["sensors"].values()))); print(f"afternoon RMSE {R['rmse']:.3f} -> {R['rmse_new']:.3f}; bias {R['bias']:+.2f} -> {R['bias_new']:+.2f}; onshore {R['onshore'][0]:+.2f} -> {R['onshore'][1]:+.2f}; offshore {R['offshore'][0]:+.2f} -> {R['offshore'][1]:+.2f}")
    for s, v in R["by_sensor"].items(): print(f"   {s:22s} {v[0]:.2f} -> {v[1]:.2f}")
    OUT.write_text(json.dumps(R, indent=1, default=float))

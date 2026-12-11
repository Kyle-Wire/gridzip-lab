"""Each ISD station as the lone anchor: city street RMSE/bias by window. For the compressor's anchor screen.
    python physics/heatc3/p45_station_table.py <out parquet> <isd-history.csv> <run dir>:<obs_centered dir>:<City>_<year> [...]"""
import sys
from pathlib import Path
import numpy as np, pandas as pd, xarray as xr
h = pd.read_csv(sys.argv[2], dtype=str); h["sid"] = h.USAF + h.WBAN; zel = h.set_index("sid")["ELEV(M)"].astype(float)
rm = lambda v: float(np.sqrt((v ** 2).mean())); rows = []
for arg in sys.argv[3:]:
    run, obc, tag = arg.split(":"); run, obc = Path(run), Path(obc); city = tag.split("_")[0]
    ds = xr.open_dataset(run / f"{tag}.nc"); la0, lo0 = float(ds.attrs["lat"]), float(ds.attrs["lon"])
    m = ds.air_temperature.to_pandas(); mo = ds.open_site_temperature_unanchored.to_pandas()
    isd = pd.read_parquet(run / f"{tag}_isd.parquet"); st = pd.read_csv(run / f"{tag}_isd_stations.csv", dtype={"sid": str}).set_index("sid")
    io = isd.pivot_table(index="time", columns="sid", values="T").reindex(m.index)
    io = io[[s for s in io.columns if "ISD_" + s in mo.columns]]
    D = io - mo[["ISD_" + s for s in io.columns]].set_axis(io.columns, axis=1)
    oc = pd.read_csv(obc / f"{city}.csv", parse_dates=["time"], dtype={"site": str})
    O = oc[oc.time.isin(m.index)].pivot_table(index="time", columns="site", values="T"); cols = [s for s in O.columns if s in m.columns]
    hl = ((m.index.hour + lo0 / 15.0) % 24).astype(int); win = pd.cut(pd.Series(hl, index=m.index), [-1, 5, 11, 17, 23], labels=["night", "morning", "afternoon", "evening"])
    for s in ["median"] + list(D.columns):
        lvl = D.median(axis=1) if s == "median" else D[s]
        E = m[cols].add(lvl, axis=0).sub(O[cols].reindex(m.index))
        r = dict(city=city, sid=s, name="plain median" if s == "median" else st.loc[s, "name"],
                 lat=np.nan if s == "median" else st.loc[s, "lat"], lon=np.nan if s == "median" else st.loc[s, "lon"],
                 elev=np.nan if s == "median" else zel.get(s, np.nan), coverage=float(lvl.notna().mean()), rmse=rm(E.stack()), bias=float(E.stack().mean()))
        for w in ["night", "morning", "afternoon", "evening"]:
            Ew = E[(win == w).values].stack(); r[f"rmse_{w}"] = rm(Ew); r[f"bias_{w}"] = float(Ew.mean())
        rows.append(r)
T = pd.DataFrame(rows); T.to_parquet(sys.argv[1]); pd.set_option("display.width", 220)
print(T[["city", "name", "elev", "coverage", "rmse", "bias", "rmse_night", "rmse_afternoon", "bias_night", "bias_afternoon"]].round(2).to_string(index=False))

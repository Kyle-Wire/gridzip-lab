"""Protocol 44: rescore a fast-loop run with ISD readings lapse-corrected to the network height before the median.
    python physics/heatc3/p44_lapse.py <run dir> <obs_centered dir> <isd-history.csv> <p40 features> <out json> [gamma]"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd, xarray as xr
RUN, OBC, HIST, FEAT, OUT = map(Path, sys.argv[1:6]); G = float(sys.argv[6]) if len(sys.argv) > 6 else 0.0065
h = pd.read_csv(HIST, dtype=str); h["sid"] = h.USAF + h.WBAN; zel = h.set_index("sid")["ELEV(M)"].astype(float)
feat = pd.read_parquet(FEAT)
CITIES = [("Bern", 2019), ("Biel", 2023), ("Amsterdam", 2018), ("Ghent", 2019), ("Rennes", 2018), ("Zurich", 2020), ("Basel", 2022)]
rows, info = [], {}
for c, y in CITIES:
    ds = xr.open_dataset(RUN / f"{c}_{y}.nc"); lo = float(ds.attrs["lon"])
    m = ds.air_temperature.to_pandas(); mo = ds.open_site_temperature_unanchored.to_pandas()
    isd = pd.read_parquet(RUN / f"{c}_{y}_isd.parquet")
    io = isd.pivot_table(index="time", columns="sid", values="T").reindex(m.index)
    io = io[[s for s in io.columns if "ISD_" + s in mo.columns]]
    zref = float(feat[feat.city == c].elev.median())
    corr = pd.Series({s: G * (zel.get(s, np.nan) - zref) for s in io.columns}).fillna(0.0)
    info[c] = dict(zref=zref, corr_K={s: round(v, 3) for s, v in corr.items()})
    off = (io + corr - mo[["ISD_" + s for s in io.columns]].set_axis(io.columns, axis=1)).median(axis=1)
    oc = pd.read_csv(OBC / f"{c}.csv", parse_dates=["time"], dtype={"site": str})
    O = oc[oc.time.isin(m.index)].pivot_table(index="time", columns="site", values="T")
    cols = [s for s in O.columns if s in m.columns]
    E = m[cols].add(off, axis=0).sub(O[cols].reindex(m.index))
    e = E.stack().rename("e").reset_index(); e.columns = ["time", "site", "e"]; e["city"] = c
    e["hl"] = ((e.time.dt.hour + lo / 15.0) % 24).astype(int); rows.append(e)
A = pd.concat(rows); A["win"] = pd.cut(A.hl, [-1, 5, 11, 17, 23], labels=["night", "morning", "afternoon", "evening"])
rm = lambda v: float(np.sqrt((v ** 2).mean()))
S = dict(gamma=G, info=info, raw=dict(rmse=rm(A.e), windows=A.groupby("win", observed=True).e.apply(rm).to_dict(),
         window_bias=A.groupby("win", observed=True).e.mean().to_dict(), cities=A.groupby("city").e.apply(rm).to_dict(),
         city_bias=A.groupby("city").e.mean().to_dict()))
OUT.write_text(json.dumps(S, indent=1)); print(json.dumps(S["raw"], indent=0)[:1500])

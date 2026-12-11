"""Protocol 45: rescore runs with the distance-weighted anchor (A13) vs the plain median.
    python physics/heatc3/p45_anchor.py <out json> <run dir>:<obs_centered dir>:<City>_<year> [...]"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd, xarray as xr
L_KM = 5.0; MERGE_KM = 1.0
rm = lambda v: float(np.sqrt((v ** 2).mean()))


def km(la0, lo0, la, lo):
    return np.hypot(111.32 * (la - la0), 111.32 * np.cos(np.radians(la0)) * (lo - lo0))


def wmedian(vals, w):
    o = np.argsort(vals); v, ww = vals[o], w[o]; c = np.cumsum(ww)
    return v[np.searchsorted(c, 0.5 * c[-1])]


def score(run, obc, tag):
    city = tag.split("_")[0]
    ds = xr.open_dataset(run / f"{tag}.nc"); la0, lo0 = float(ds.attrs["lat"]), float(ds.attrs["lon"])
    m = ds.air_temperature.to_pandas(); mo = ds.open_site_temperature_unanchored.to_pandas()
    isd = pd.read_parquet(run / f"{tag}_isd.parquet"); st = pd.read_csv(run / f"{tag}_isd_stations.csv", dtype={"sid": str}).set_index("sid")
    io = isd.pivot_table(index="time", columns="sid", values="T").reindex(m.index)
    io = io[[s for s in io.columns if "ISD_" + s in mo.columns]]
    D = io - mo[["ISD_" + s for s in io.columns]].set_axis(io.columns, axis=1)
    plain = D.median(axis=1)
    # merge stations within 1 km (greedy), then weights by distance to the network centre
    sids = list(D.columns); groups = []
    for s in sids:
        for g in groups:
            if km(st.loc[g[0], "lat"], st.loc[g[0], "lon"], st.loc[s, "lat"], st.loc[s, "lon"]) < MERGE_KM:
                g.append(s); break
        else:
            groups.append([s])
    G = pd.DataFrame({g[0]: D[g].mean(axis=1) for g in groups})
    w = np.array([np.exp(-km(la0, lo0, st.loc[g[0], "lat"], st.loc[g[0], "lon"]) / L_KM) for g in groups])
    def wm(row):
        ok = row.notna().values
        return wmedian(row.values[ok], w[ok]) if ok.any() else np.nan
    weighted = G.apply(wm, axis=1)
    oc = pd.read_csv(obc / f"{city}.csv", parse_dates=["time"], dtype={"site": str})
    O = oc[oc.time.isin(m.index)].pivot_table(index="time", columns="site", values="T")
    cols = [s for s in O.columns if s in m.columns]; out = {}
    for name, lvl in (("plain", plain), ("weighted", weighted)):
        E = m[cols].add(lvl, axis=0).sub(O[cols].reindex(m.index))
        e = E.stack().rename("e").reset_index(); e.columns = ["time", "site", "e"]
        e["hl"] = ((e.time.dt.hour + lo0 / 15.0) % 24).astype(int)
        e["win"] = pd.cut(e.hl, [-1, 5, 11, 17, 23], labels=["night", "morning", "afternoon", "evening"])
        out[name] = e
    return out, dict(groups=groups, weights=[round(float(x), 3) for x in w])


res, allp, allw = {}, [], []
for arg in sys.argv[2:]:
    run, obc, tag = arg.split(":"); o, info = score(Path(run), Path(obc), tag); c = tag.split("_")[0]
    for k in o: o[k]["city"] = c
    res[c] = dict(info, plain=rm(o["plain"].e), weighted=rm(o["weighted"].e),
                  windows={w: [rm(o["plain"][o["plain"].win == w].e), rm(o["weighted"][o["weighted"].win == w].e)] for w in ["night", "morning", "afternoon", "evening"]})
    if c != "Melbourne": allp.append(o["plain"]); allw.append(o["weighted"])
P, W = pd.concat(allp), pd.concat(allw)
res["DEV_pooled"] = dict(plain=rm(P.e), weighted=rm(W.e))
Path(sys.argv[1]).write_text(json.dumps(res, indent=1, default=str))
for c, v in res.items():
    if "plain" in v: print(c, round(v["plain"], 4), round(v["weighted"], 4), "d", round(v["weighted"] - v["plain"], 4), v.get("weights", ""))

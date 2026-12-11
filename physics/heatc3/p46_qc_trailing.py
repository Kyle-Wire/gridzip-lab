"""Protocol 46 A1: anchor QC with a TRAILING 30-day window (causal, as run() could do online) vs plain median."""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd, xarray as xr
THR = 1.5; rm = lambda v: float(np.sqrt((v ** 2).mean())); res = {}; allp, allq = [], []
for arg in sys.argv[2:]:
    run, obc, tag = arg.split(":"); run, obc = Path(run), Path(obc); city = tag.split("_")[0]
    ds = xr.open_dataset(run / f"{tag}.nc"); lo0 = float(ds.attrs["lon"])
    m = ds.air_temperature.to_pandas(); mo = ds.open_site_temperature_unanchored.to_pandas()
    isd = pd.read_parquet(run / f"{tag}_isd.parquet"); st = pd.read_csv(run / f"{tag}_isd_stations.csv", dtype={"sid": str}).set_index("sid")
    io = isd.pivot_table(index="time", columns="sid", values="T").reindex(m.index)
    io = io[[s for s in io.columns if "ISD_" + s in mo.columns]]
    D = io - mo[["ISD_" + s for s in io.columns]].set_axis(io.columns, axis=1)
    hl = ((m.index.hour + lo0 / 15.0) % 24).astype(int); win = pd.Series(pd.cut(hl, [-1, 5, 11, 17, 23], labels=["night", "morning", "afternoon", "evening"]), index=m.index)
    keep, dep = list(D.columns), {}
    lvl_qc = D.median(axis=1)
    if len(D.columns) >= 3:
        dd = pd.DataFrame({s: D[s] - D.drop(columns=s).median(axis=1) for s in D.columns})
        mask = pd.DataFrame(True, index=D.index, columns=D.columns)
        for w in ["night", "morning", "afternoon", "evening"]:
            sel = (win == w).values
            roll = dd[sel].rolling("30D", min_periods=24).mean().reindex(D.index).ffill()   # trailing, this window only
            mask &= ~(roll.abs() > THR).fillna(False)
        lvl_qc = D.where(mask).median(axis=1).fillna(D.median(axis=1))
        dep = {s: float((~mask[s]).mean()) for s in D.columns}
        keep = [s for s in D.columns if dep[s] < 0.5]
    oc = pd.read_csv(obc / f"{city}.csv", parse_dates=["time"], dtype={"site": str})
    O = oc[oc.time.isin(m.index)].pivot_table(index="time", columns="site", values="T"); cols = [s for s in O.columns if s in m.columns]
    out = {}
    for name, lvl in (("plain", D.median(axis=1)), ("qc", lvl_qc)):
        E = m[cols].add(lvl, axis=0).sub(O[cols].reindex(m.index))
        e = E.stack().rename("e").reset_index(); e.columns = ["time", "site", "e"]; e["win"] = win.reindex(e.time).values; out[name] = e
    res[city] = dict(dropped=[f"{s} {st.loc[s, 'name']}" for s in D.columns if s not in keep], departures=dep,
                     plain=rm(out["plain"].e), qc=rm(out["qc"].e),
                     windows={w: [rm(out["plain"][out["plain"].win == w].e), rm(out["qc"][out["qc"].win == w].e)] for w in ["night", "morning", "afternoon", "evening"]})
    if city != "Melbourne": allp.append(out["plain"]); allq.append(out["qc"])
res["DEV_pooled"] = dict(plain=rm(pd.concat(allp).e), qc=rm(pd.concat(allq).e))
Path(sys.argv[1]).write_text(json.dumps(res, indent=1, default=str))
for c, v in res.items():
    print(c, round(v["plain"], 4), round(v["qc"], 4), "d", round(v["qc"] - v["plain"], 4), v.get("dropped", ""))

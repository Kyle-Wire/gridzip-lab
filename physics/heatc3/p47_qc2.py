"""Protocol 47H: model-referee anchor QC for 1-2 station cities, on top of A14 (3+ stations). Usage as p46_qc.py:
python p47_qc2.py out.json <run_dir>:<obs_centered_dir>:<tag> ...   (tag like Basel_2022; Melbourne reported only)."""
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
    wm = {s: D[s].groupby(win.values, observed=True).mean().round(3).to_dict() for s in D.columns}
    keep14 = list(D.columns)
    if len(D.columns) >= 3:
        dep = {s: (D[s] - D.drop(columns=s).median(axis=1)).groupby(win.values, observed=True).mean().to_dict() for s in D.columns}
        keep14 = [s for s in D.columns if max(abs(v) for v in dep[s].values()) <= THR]
        keep = keep14
    else:
        ok = {s: max(abs(v) for v in wm[s].values()) <= THR for s in D.columns}
        keep = [s for s in D.columns if ok[s] or not any(ok[o] for o in D.columns if o != s)]
        if not keep: keep = list(D.columns)
    alike = len(D.columns) == 2 and all(abs(wm[D.columns[0]][w] - wm[D.columns[1]][w]) < 0.5 for w in wm[D.columns[0]])
    oc = pd.read_csv(obc / f"{city}.csv", parse_dates=["time"], dtype={"site": str})
    O = oc[oc.time.isin(m.index)].pivot_table(index="time", columns="site", values="T"); cols = [s for s in O.columns if s in m.columns]
    out = {}
    for name, lvl in (("a14", D[keep14].median(axis=1)), ("p47", D[keep].median(axis=1))):
        E = m[cols].add(lvl, axis=0).sub(O[cols].reindex(m.index))
        e = E.stack().rename("e").reset_index(); e.columns = ["time", "site", "e"]; e["win"] = win.reindex(e.time).values; out[name] = e
    res[city] = dict(n_stations=len(D.columns), window_mean_D=wm, alike=alike,
                     dropped=[f"{s} {st.loc[s, 'name']}" for s in D.columns if s not in keep],
                     a14=rm(out["a14"].e), p47=rm(out["p47"].e),
                     windows={w: [rm(out["a14"][out["a14"].win == w].e), rm(out["p47"][out["p47"].win == w].e)] for w in ["night", "morning", "afternoon", "evening"]},
                     bias={w: [float(out["a14"][out["a14"].win == w].e.mean()), float(out["p47"][out["p47"].win == w].e.mean())] for w in ["night", "morning", "afternoon", "evening"]})
    if city != "Melbourne": allp.append(out["a14"]); allq.append(out["p47"])
res["DEV_pooled"] = dict(a14=rm(pd.concat(allp).e), p47=rm(pd.concat(allq).e))
Path(sys.argv[1]).write_text(json.dumps(res, indent=1, default=str))
for c, v in res.items():
    print(c, v.get("n_stations", ""), round(v["a14"], 4), round(v["p47"], 4), "d", round(v["p47"] - v["a14"], 4), v.get("dropped", ""), "alike" if v.get("alike") else "")

"""Protocol 48H (HeatSim/EXP-2026-007): night anchors and station siting. Usage:
python exp007_score.py out.json tpi.csv <run_dir>:<obs_centered_dir>:<tag> ...   (tag like Berlin_2020)
Baseline = A14 anchor (Protocol 46 QC, 3+ stations). Rule N1: in the night window only (local 0-5 h), drop anchors with
TPI < -20 m (hollow / cold-pool sites); keep at least one (the highest TPI). Other windows unchanged. Stations missing
from tpi.csv are kept and listed. Reports per city: night bias, night RMSE (A14 and N1), anchor TPIs, and the observed
and modelled night street-minus-anchor contrast (report only)."""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd, xarray as xr
THR, HOLLOW = 1.5, -20.0; rm = lambda v: float(np.sqrt((v ** 2).mean())); res = {}
tpi = pd.read_csv(sys.argv[2], dtype={"sid": str}).drop_duplicates("sid").set_index("sid").tpi
for arg in sys.argv[3:]:
    run, obc, tag = arg.split(":"); run, obc = Path(run), Path(obc); city = tag.split("_")[0]
    if not (run / f"{tag}.nc").exists() or not (run / f"{tag}_isd.parquet").exists():
        res[city] = dict(skipped="no run or no ISD stations"); continue
    ds = xr.open_dataset(run / f"{tag}.nc"); lo0 = float(ds.attrs["lon"])
    m = ds.air_temperature.to_pandas(); mo = ds.open_site_temperature_unanchored.to_pandas()
    isd = pd.read_parquet(run / f"{tag}_isd.parquet"); st = pd.read_csv(run / f"{tag}_isd_stations.csv", dtype={"sid": str}).set_index("sid")
    io = isd.pivot_table(index="time", columns="sid", values="T").reindex(m.index)
    io = io[[s for s in io.columns if "ISD_" + s in mo.columns]]
    D = io - mo[["ISD_" + s for s in io.columns]].set_axis(io.columns, axis=1)
    hl = ((m.index.hour + lo0 / 15.0) % 24).astype(int); win = pd.Series(pd.cut(hl, [-1, 5, 11, 17, 23], labels=["night", "morning", "afternoon", "evening"]), index=m.index)
    keep14 = list(D.columns)
    if len(D.columns) >= 3:
        dep = {s: (D[s] - D.drop(columns=s).median(axis=1)).groupby(win.values, observed=True).mean().to_dict() for s in D.columns}
        keep14 = [s for s in D.columns if max(abs(v) for v in dep[s].values()) <= THR]
    t = {s: (float(tpi[s]) if s in tpi.index else None) for s in D.columns}
    keepN = [s for s in keep14 if t[s] is None or t[s] >= HOLLOW] or [max(keep14, key=lambda s: -1e9 if t[s] is None else t[s])]
    a14 = D[keep14].median(axis=1); n1 = a14.copy(); night = (win == "night").values; n1[night] = D[keepN].median(axis=1)[night]
    oc = pd.read_csv(obc / f"{city}.csv", parse_dates=["time"], dtype={"site": str})
    O = oc[oc.time.isin(m.index)].pivot_table(index="time", columns="site", values="T"); cols = [s for s in O.columns if s in m.columns]
    out = {}
    for name, lvl in (("a14", a14), ("n1", n1)):
        E = m[cols].add(lvl, axis=0).sub(O[cols].reindex(m.index))
        e = E.stack().rename("e").reset_index(); e.columns = ["time", "site", "e"]; e["win"] = win.reindex(e.time).values; out[name] = e.dropna()
    nt = m.index[night]
    obs_c = float(O[cols].reindex(nt).mean(axis=1).mean() - io[keep14].reindex(nt).median(axis=1).mean())
    mod_c = float(m[cols].reindex(nt).mean(axis=1).mean() - mo[["ISD_" + s for s in keep14]].reindex(nt).median(axis=1).mean())
    ne = {k: v[v.win == "night"].e for k, v in out.items()}
    res[city] = dict(tag=tag, n_sensors=len(cols), n_stations=len(D.columns),
                     stations={s: dict(name=st.loc[s, "name"], tpi=t[s], a14=s in keep14, n1=s in keepN) for s in D.columns},
                     all_flat=all(t[s] is not None and abs(t[s]) <= 20 for s in keep14), rule_bites=sorted(keepN) != sorted(keep14),
                     night_bias_a14=float(ne["a14"].mean()), night_bias_n1=float(ne["n1"].mean()),
                     night_rmse_a14=rm(ne["a14"]), night_rmse_n1=rm(ne["n1"]), all_rmse_a14=rm(out["a14"].e), all_rmse_n1=rm(out["n1"].e),
                     night_contrast_obs=obs_c, night_contrast_model=mod_c, n_night=int(len(ne["a14"])))
Path(sys.argv[1]).write_text(json.dumps(res, indent=1, default=str))
for c, v in res.items():
    if "skipped" in v: print(c, "SKIPPED", v["skipped"]); continue
    print(f"{c:11s} st {v['n_stations']} flat {v['all_flat']!s:5s} bites {v['rule_bites']!s:5s} night bias {v['night_bias_a14']:+.3f} -> {v['night_bias_n1']:+.3f} K"
          f"  night rmse {v['night_rmse_a14']:.3f} -> {v['night_rmse_n1']:.3f}  contrast obs {v['night_contrast_obs']:+.2f} model {v['night_contrast_model']:+.2f}")

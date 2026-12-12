"""HeatSim/EXP-2026-006: night residual table (A14-anchored c3f runs) + physlib.residuals.gate.
python physics/heatc3/exp006_night_gate.py <runs_dir> <obs_centered_dir> <forcing_dir> <out_dir> City_year ...
Night = local hours 0-5. Group = city. D (anchor increment) is uses_obs."""
import sys, glob, json
from pathlib import Path
import numpy as np, pandas as pd, xarray as xr
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from physlib import residuals as R
run, obc, fdir, out = map(Path, sys.argv[1:5]); tags = sys.argv[5:]; THR = 1.5
site = pd.read_parquet(Path(__file__).resolve().parents[2] / "results/physics/p40_site_features.parquet")
fs = sorted(glob.glob(str(fdir / "cds_[0-9-]*.parquet"))); rows = []
for tag in tags:
    city = tag.split("_")[0]; ds = xr.open_dataset(run / f"{tag}.nc"); la, lo = ds.attrs["lat"], ds.attrs["lon"]
    m = ds.air_temperature.to_pandas(); mo = ds.open_site_temperature_unanchored.to_pandas()
    isd = pd.read_parquet(run / f"{tag}_isd.parquet"); io = isd.pivot_table(index="time", columns="sid", values="T").reindex(m.index)
    io = io[[s for s in io.columns if "ISD_" + s in mo.columns]]; st = mo[["ISD_" + s for s in io.columns]].set_axis(io.columns, axis=1); D = io - st
    hl = ((m.index.hour + lo / 15.0) % 24).astype(int); win = pd.Series(pd.cut(hl, [-1, 5, 11, 17, 23], labels=["night", "morning", "afternoon", "evening"]), index=m.index)
    keep = list(D.columns)
    if len(D.columns) >= 3:
        dep = {s: (D[s] - D.drop(columns=s).median(axis=1)).groupby(win.values, observed=True).mean() for s in D.columns}
        keep = [s for s in D.columns if dep[s].abs().max() <= THR]
    lvl = D[keep].median(axis=1); y = str(m.index[0].year)
    fp = min([p for p in fs if y in Path(p).name], key=lambda p: (float(Path(p).name.split("_")[1]) - la) ** 2 + (float(Path(p).name.split("_")[2]) - lo) ** 2)
    F = pd.read_parquet(fp).reindex(m.index)
    oc = pd.read_csv(obc / f"{city}.csv", parse_dates=["time"], dtype={"site": str}); O = oc[oc.time.isin(m.index)].pivot_table(index="time", columns="site", values="T")
    cols = [s for s in O.columns if s in m.columns]
    E = m[cols].add(lvl, axis=0).sub(O[cols].reindex(m.index)); C = m[cols].sub(st[keep].mean(axis=1), axis=0)
    e = E.stack().rename("e").reset_index(); e.columns = ["time", "site", "e"]
    c = C.stack().rename("contrast_model").reset_index(); c.columns = ["time", "site", "contrast_model"]
    e = e.merge(c, on=["time", "site"]); e["win"] = win.reindex(e.time).values; e = e[e.win == "night"]
    e = e.merge(pd.DataFrame(dict(time=m.index, U=F.U.values, cloud=F.cloud.values, D=lvl.values)), on="time")
    e["city"] = city; e = e.merge(site[["city", "site", "built50", "tree50", "built250", "tree250"]], on=["city", "site"], how="left"); rows.append(e)
A = pd.concat(rows, ignore_index=True).dropna(subset=["e", "U", "cloud", "contrast_model", "built50", "tree50", "built250", "tree250", "D"])
A["time"] = A.time.astype("int64")
meta = dict(engine="HeatSim", commit="7313c7d c3f (PAIR 0.5, GTOP_NIGHT 0.4) + A14", run="EXP-2026-006 night", bucket="DEV", y="e",
            y_def="model minus observed street air temperature, A14-anchored", unit="K", groups="city", order="time",
            inputs={k: dict(unit=u, meaning=mn, uses_obs=uo, cap=None) for k, u, mn, uo in [
                ("U", "m/s", "ERA5 10 m wind", False), ("cloud", "1", "ERA5 total cloud", False), ("contrast_model", "K", "model street minus model station", False),
                ("built50", "1", "built cover 50 m", False), ("tree50", "1", "tree cover 50 m", False), ("built250", "1", "built cover 250 m", False),
                ("tree250", "1", "tree cover 250 m", False), ("D", "K", "anchor increment ISD minus model station", True)]})
out.mkdir(parents=True, exist_ok=True); p = R.write(A, meta, out / "exp006_night.parquet")
res = R.gate(R.load(p)); (out / "exp006_gate.json").write_text(json.dumps(res, indent=1, default=float))
print("rows", len(A), "cities", A.city.nunique(), "night bias K by city", A.groupby("city").e.mean().round(3).to_dict())
for k, r in res["inputs"].items(): print(k, r["status"], "rho", round(r["rho"], 3), "fam_p", r["fam_p"], "gain", round(r.get("gain", float("nan")), 4))
print("bar", round(res["bar"], 4), "typical", round(res["typical"], 4), "planted_power", res.get("planted_power"), "leads", res["leads"])

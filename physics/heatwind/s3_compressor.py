"""Protocol 21, S3: do HeatSim 0.7.0's street-to-street errors follow the wind? Physics compressor (physlib) on the
spent street-sensor networks (12 FAIRUrbTemp cities + NYC 2018-19, 1 Jul-15 Aug), one ERA5 10 m wind per city-hour.

Reading: y = observed departure from the network's hourly median minus the model's departure, with each sensor's
own mean removed (static mounting/site offsets cannot be told from wind physics here). Every term is demeaned per
sensor the same way. Wind enters only through terms that differ between sensors (wind x site), because every sensor
in a city shares one wind.
    python physics/heatwind/s3_compressor.py <street_residuals.csv> <out dir>
"""
import json, math, sys
from pathlib import Path
import numpy as np, pandas as pd
from physlib import engine as E, guards as Gd
from physlib.engine import Term

src, out = Path(sys.argv[1]), Path(sys.argv[2]); out.mkdir(parents=True, exist_ok=True)
STEP_H = 3          # every 3rd hour, to keep the search affordable and thin the hour-to-hour correlation
G = E.Grid(0.05, -15.0, 15.0)

d = pd.read_csv(src, usecols=["city", "sensor_id", "lat", "lon", "time_utc", "obs_C", "model_C", "open_site_C", "wind10_ms",
                              "wdir10_deg", "svf_100", "building_100m", "tree_100m"])
d["t"] = pd.to_datetime(d.time_utc)
d = d[d.t.dt.hour % STEP_H == 0].dropna(subset=["obs_C", "model_C", "wind10_ms"]).copy()
d["net"] = d.city.where(d.city != "NYC", d.city + d.t.dt.year.astype(str))
grp = d.groupby(["net", "t"])
d["n_hr"] = grp.obs_C.transform("size")
d = d[d.n_hr >= 8].copy(); grp = d.groupby(["net", "t"])
d["obs_dep"] = d.obs_C - grp.obs_C.transform("median")
d["mod_dep"] = d.model_C - grp.model_C.transform("median")
d["exc_dep"] = (d.model_C - d.open_site_C) - grp.model_C.transform(lambda s: 0) * 0
d["exc_dep"] = d.exc_dep - d.groupby(["net", "t"]).exc_dep.transform("median")
# sensor position relative to the network centroid (km) and along-wind position (toward where the air goes)
c = d.groupby("net")[["lat", "lon"]].transform("mean")
dx = (d.lon - c.lon) * 111.32 * np.cos(np.radians(c.lat)); dy = (d.lat - c.lat) * 111.32
th = np.radians(d.wdir10_deg)
d["down_km"] = dx * -np.sin(th) + dy * -np.cos(th)
U = np.maximum(d.wind10_ms.values, 0.5)
hloc = ((d.t.dt.hour + d.lon / 15.0) % 24).values
d["y"] = d.obs_dep - d.mod_dep
key = d.city + "|" + d.sensor_id.astype(str)


def dm(v):
    v = pd.Series(np.asarray(v, float), index=d.index)
    return (v - v.groupby(key.values).transform("mean")).values


y = dm(d.y)
md = d.mod_dep.values; ex = d.exc_dep.values; dn = d.down_km.values
night = ((hloc < 6) | (hloc >= 20)).astype(float)
ctx = {
    "md": dm(md), "md_calm": dm(md / U), "md_lnU": dm(md * np.log(U)), "ex_calm": dm(ex / U),
    "down": dm(dn), "down_calm": dm(dn / U), "md_night": dm(md * night),
    "md_cos": dm(md * np.cos(2 * np.pi * hloc / 24)), "md_sin": dm(md * np.sin(2 * np.pi * hloc / 24)),
}
WIND = {"md_calm", "md_lnU", "ex_calm", "down", "down_calm"}


def lib():
    from physlib.terms import HEAT_WIND
    return list(HEAT_WIND)


nets = d.net.values
folds = [(f"leave out {n}", np.where(nets != n)[0], np.where(nets == n)[0]) for n in sorted(set(nets))]
res = Gd.analyse(lib(), ctx, y, G, grammar=False, robust=True, groups=None, folds=folds, bootstrap_B=0, null_N=0,
                 neighbour=False, name="HeatSim 0.7.0 street departures vs wind (protocol 21 S3)")
sd0 = float(np.std(y))
# how much of the reading each family can carry: best formula with controls only vs controls + wind
ctrl = ["md", "md_night", "md_cos", "md_sin"]
built = E.assemble(lib(), ctx, len(y)); L = E.library_info(built)
def fit(names):
    X = np.column_stack([ctx[n] for n in names]); b, *_ = np.linalg.lstsq(X, y, rcond=None); r = y - X @ b
    return float(np.std(r)), dict(zip(names, np.round(b, 4).tolist()))
sd_ctrl, b_ctrl = fit(ctrl); sd_all, b_all = fit(ctrl + sorted(WIND))
# per-wind-bin view: observed spread, model spread, departure error (all K), every network pooled
bins = [0, 1, 2, 3, 4, 6, 99]
d["ub"] = pd.cut(d.wind10_ms, bins, right=False)
tab = d.groupby("ub", observed=True).apply(lambda g: pd.Series(dict(n=len(g), obs_spread=g.obs_dep.std(), model_spread=g.mod_dep.std(),
                                                     dep_err=(g.obs_dep - g.mod_dep).std(),
                                                     slope=np.polyfit(g.mod_dep, g.obs_dep, 1)[0]))).reset_index()
tab["ub"] = tab.ub.astype(str)
summary = {"n": int(len(y)), "sensors": int(key.nunique()), "networks": sorted(set(nets)), "sd_y_K": sd0,
           "winner": res["winner"], "transfers": res["transfers"], "holdout": res["holdout"],
           "sd_controls_only_K": sd_ctrl, "coef_controls": b_ctrl, "sd_controls_plus_wind_K": sd_all, "coef_all": b_all,
           "wind_share_of_variance": 1 - (sd_all / sd_ctrl) ** 2, "by_wind": tab.to_dict("records"),
           "ranked": res["ranked"], "ladder": res["ladder"]}
(out / "s3_compressor.json").write_text(json.dumps(summary, indent=1, default=str))
d[["net", "wind10_ms", "obs_dep", "mod_dep", "down_km"]].assign(y=y).sample(min(200000, len(d)), random_state=0).to_parquet(out / "s3_sample.parquet")
print(json.dumps({k: summary[k] for k in ("n", "sensors", "sd_y_K", "sd_controls_only_K", "sd_controls_plus_wind_K", "wind_share_of_variance", "transfers")}, indent=1))
print("winner", res["winner"].get("terms"), res["winner"].get("bits_saved_per_reading", ""))
print(tab.round(3).to_string())
for h in res["holdout"]: print(h.get("fold"), {k: h[k] for k in h if k in ("transfers", "bits_saved_per_reading", "sd_ratio")})

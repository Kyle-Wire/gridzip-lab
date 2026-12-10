"""Protocol 21 follow-up S4 (1 Dec 2026, Kyle: "I feel like that matters for the air temp"): could street-level
wind explain the street-to-street spread HeatSim underplays? Post hoc, spent data (NYC 2018-19 sensors, the only
network with site geometry: sky view, building height and cover, trees within 30/100 m).

Each sensor's error (observed minus modelled departure from the hourly network median) is split into calm hours
(10 m wind < 2 m/s) and windy hours (>= 4 m/s). Wind can only act through the difference: a sheltered street that
stays warm because it is poorly ventilated must be warmer than modelled in calm air by more than in wind. So:
  static   = mean error over all hours, per sensor      (includes mounting, materials, shade: not wind-specific)
  calm_gap = mean error in calm hours - in windy hours  (the wind-specific part)
Both are regressed on shelter proxies with 5-fold CV by sensor; R^2 on held-out sensors is reported.
    python physics/heatwind/s4_shelter.py <street_residuals.csv> <out dir>
"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd

src, out = Path(sys.argv[1]), Path(sys.argv[2])
cols = ["city", "sensor_id", "time_utc", "obs_C", "model_C", "wind10_ms", "svf_10", "svf_100", "bld_height_30m", "building_30m",
        "building_100m", "tree_30m", "impervious_30m", "lon"]
d = pd.read_csv(src, usecols=cols); d = d[d.city.str.contains("New", case=False) | d.city.str.contains("NYC")].copy()
d["t"] = pd.to_datetime(d.time_utc); g = d.groupby("t")
d["y"] = (d.obs_C - g.obs_C.transform("median")) - (d.model_C - g.model_C.transform("median"))
hl = (d.t.dt.hour + d.lon / 15) % 24; d["night"] = (hl < 6) | (hl >= 20)
P = ["svf_10", "svf_100", "bld_height_30m", "building_30m", "building_100m", "tree_30m", "impervious_30m"]
res = {}
for part, m in (("all", np.ones(len(d), bool)), ("night", d.night.values), ("day", ~d.night.values)):
    dd = d[m]
    s = dd.groupby("sensor_id").agg(static=("y", "mean"), **{p: (p, "first") for p in P})
    calm = dd[dd.wind10_ms < 2].groupby("sensor_id").y.mean(); windy = dd[dd.wind10_ms >= 4].groupby("sensor_id").y.mean()
    s["calm_gap"] = calm - windy
    s = s.dropna()
    X = s[P].values; X = (X - X.mean(0)) / X.std(0); X = np.column_stack([np.ones(len(s)), X])
    rng = np.random.default_rng(0); fold = rng.integers(0, 5, len(s))
    r = {"n_sensors": int(len(s))}
    for tgt in ("static", "calm_gap"):
        yv = s[tgt].values; pred = np.zeros_like(yv)
        for k in range(5):
            tr = fold != k; b, *_ = np.linalg.lstsq(X[tr], yv[tr], rcond=None); pred[~tr] = X[~tr] @ b
        b, *_ = np.linalg.lstsq(X, yv, rcond=None)
        r[tgt] = dict(sd_K=float(yv.std()), cv_r2=float(1 - np.mean((yv - pred) ** 2) / yv.var()),
                      coef_per_sd=dict(zip(P, np.round(b[1:], 3).tolist())))
    # noise floor of calm_gap: shuffle hours' wind labels within sensor
    sh = []
    for i in range(20):
        dd2 = dd.copy(); dd2["w"] = dd2.groupby("sensor_id").wind10_ms.transform(lambda v: v.sample(frac=1, random_state=i).values)
        c = dd2[dd2.w < 2].groupby("sensor_id").y.mean() - dd2[dd2.w >= 4].groupby("sensor_id").y.mean()
        sh.append(float(c.dropna().std()))
    r["calm_gap_sd_if_wind_did_nothing_K"] = float(np.mean(sh))
    res[part] = r
(out / "s4_shelter.json").write_text(json.dumps(res, indent=1))
print(json.dumps(res, indent=1))

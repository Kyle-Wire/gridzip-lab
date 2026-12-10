"""Heat afternoons, Zurich and Basel, c3f model (rule: PROTOCOL-38C A12, written before the table was opened).
Weather inputs on city-day afternoon means (rows = days, groups = weeks, rotation null in date order);
site inputs on per-sensor afternoon means (rows = sensors).  e = model minus sensor, K.
python -m physics.sweep38.heat_afternoon -> results/physics/sweep38/heat_afternoon.json"""
import json, pathlib
import numpy as np, pandas as pd
from physlib import causal as C, scan as S

T = "/mnt/project-files/heat-error-research/tables/p43_c3f_afternoon_zurich_basel.parquet"; OUT = pathlib.Path(__file__).resolve().parents[2] / "results/physics/sweep38/heat_afternoon.json"
W = ["level", "U", "S", "cloud", "contrast_model", "station_model_mean", "wind_south", "wind_west"]; SITE = ["built50", "tree50", "built250", "tree250", "water_dist"]

if __name__ == "__main__":
    d = pd.read_parquet(T).dropna(subset=["e", "level"]); d["wind_south"] = -np.cos(np.radians(d.wdir)); d["wind_west"] = -np.sin(np.radians(d.wdir)); d["day"] = d.time.dt.floor("D"); R = {}
    for c, x in d.groupby("city"):
        g = x.groupby("day")[["e"] + W].mean().sort_index(); wk = ((g.index - g.index[0]).days // 7).values; y = g.e.values; X = {k: g[k].values for k in W}
        sc = S.screen(y, X, wk, n_perm=999, seed=38, order=np.arange(len(g)), shift=True)["signals"]; r = dict(days=len(g), sensors=int(x.site.nunique()), mean=float(x.e.mean()), day_sd=float(y.std()), typical=C._typ(y), weather={}, site={})
        print(f"\n{c}: {r['sensors']} sensors, {r['days']} days, afternoon mean {r['mean']:+.2f} K, day-to-day sd {r['day_sd']:.2f}, median |day mean| {r['typical']:.2f}; anchors: {x.anchors.iloc[0]}")
        for k in W:
            gf = C.gain_forecast(y, X[k], wk, n_boot=300, seed=38); r["weather"][k] = dict(rho=sc[k]["rho"], p=sc[k]["p"], fam_p=sc[k]["fam_p"], gain=gf["gain"], lo=gf["lo"], hi=gf["hi"])
            print(f"   {k:19s} rho {sc[k]['rho']:+.2f} fam p {sc[k]['fam_p']:.3f} line gain {gf['gain']:+.3f} ({gf['lo']:+.3f}..{gf['hi']:+.3f})")
        s = x.groupby("site")[["e"] + SITE].mean(); ys = s.e.values; Xs = {k: s[k].values for k in SITE if s[k].std() > 0}; ss = S.screen(ys, Xs, None, n_perm=999, seed=38)["signals"]; r["sensor_sd"] = float(ys.std())
        print(f"   sensors: sd of per-sensor afternoon mean {ys.std():.2f} K")
        for k in Xs:
            r["site"][k] = dict(rho=ss[k]["rho"], fam_p=ss[k]["fam_p"]); print(f"   {k:19s} rho {ss[k]['rho']:+.2f} fam p {ss[k]['fam_p']:.3f}")
        # the level itself: what the anchor adds each afternoon, and the error with the anchor's share shown
        r["level_mean"] = float(g.level.mean()); r["level_sd"] = float(g.level.std()); print(f"   anchor increment: mean {r['level_mean']:+.2f} K, day sd {r['level_sd']:.2f}; error by hour:", x.groupby("hl").e.mean().round(2).to_dict())
        R[c] = r
    OUT.write_text(json.dumps(R, indent=1, default=float))

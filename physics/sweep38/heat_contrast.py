"""Price for a switch that scales the model's daytime street-minus-station contrast (heat thread ask, 10 Dec ~4:50 PM ET).
Zurich and Basel afternoons, c3f. e = model - sensor; a switch with scale k changes each sensor-hour by -(1 - k) * contrast_model.
Two versions: 'all' scales the whole contrast; 'spread' scales only each sensor's departure from the network's hourly mean
contrast (the level is left to the anchor). k is fitted in one city and applied to the other (and by leave-days-out within).
python -m physics.sweep38.heat_contrast -> results/physics/sweep38/heat_contrast.json"""
import json, pathlib
import numpy as np, pandas as pd

T = "/mnt/project-files/heat-error-research/tables/p43_c3f_afternoon_zurich_basel.parquet"; OUT = pathlib.Path(__file__).resolve().parents[2] / "results/physics/sweep38/heat_contrast.json"
r = lambda v: float(np.sqrt(np.mean(np.asarray(v, float) ** 2)))
def best(e, c): return float(1 - (e * c).sum() / (c * c).sum())                 # k minimising sum (e - (1-k) c)^2

if __name__ == "__main__":
    d = pd.read_parquet(T).dropna(subset=["e", "contrast_model"]); d["c_all"] = d.contrast_model.astype(float); d["c_spread"] = d.c_all - d.groupby(["city", "time"]).c_all.transform("mean")
    d["e_dm"] = d.e - d.groupby(["city", "time"]).e.transform("mean"); R = {}; cities = sorted(d.city.unique())
    for v, ecol in (("all", "e"), ("spread", "e")):
        c = "c_" + v; R[v] = {}
        for city in cities:
            x = d[d.city == city]; o = d[d.city != city]; k_own = best(x[ecol].values, x[c].values); k_other = best(o[ecol].values, o[c].values); new = x.e - (1 - k_other) * x[c]; own = x.e - (1 - k_own) * x[c]
            days = x.time.dt.floor("D"); u = days.unique(); rng = np.random.default_rng(38); bs = []
            for _ in range(300):
                pick = rng.choice(u, len(u)); i = np.concatenate([np.flatnonzero((days == p).values) for p in pick]); bs.append(r(x.e.values[i]) - r(new.values[i]))
            sm = x.groupby("site").agg(e=("e", "mean"), n=("e", "size")); smn = (x.assign(n_=new)).groupby("site").n_.mean()
            R[v][city] = dict(sd_contrast=float(x[c].std()), mean_contrast=float(x[c].mean()), k_own=k_own, k_other=k_other, rmse=r(x.e), rmse_other_k=r(new), gain=r(x.e) - r(new), lo=float(np.quantile(bs, 0.1)), hi=float(np.quantile(bs, 0.9)), gain_own_k=r(x.e) - r(own),
                              bias=float(x.e.mean()), bias_new=float(new.mean()), sensor_sd=float(sm.e.std()), sensor_sd_new=float(smn.std()))
            q = R[v][city]; print(f"{v:6s} {city:7s} contrast mean {q['mean_contrast']:+.2f} sd {q['sd_contrast']:.2f}; best k own {k_own:.2f}, from other city {k_other:.2f}; afternoon RMSE {q['rmse']:.3f} -> {q['rmse_other_k']:.3f} (gain {q['gain']:+.3f}, {q['lo']:+.3f}..{q['hi']:+.3f}; own k {q['gain_own_k']:+.3f}); bias {q['bias']:+.2f} -> {q['bias_new']:+.2f}; sensor spread {q['sensor_sd']:.2f} -> {q['sensor_sd_new']:.2f}")
    # how much of the per-sensor afternoon mean error does the model's own per-sensor contrast explain (sensors as rows)
    for city in cities:
        s = d[d.city == city].groupby("site")[["e", "c_all", "built50", "tree50"]].mean(); R["sensor_" + city] = dict(rho_e_contrast=float(s.e.corr(s.c_all, method="spearman")), slope=float(np.polyfit(s.c_all, s.e, 1)[0]), rho_contrast_built=float(s.c_all.corr(s.built50, method="spearman")), n=len(s))
        print(city, R["sensor_" + city])
    OUT.write_text(json.dumps(R, indent=1, default=float))

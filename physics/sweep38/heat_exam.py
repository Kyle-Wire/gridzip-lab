"""Forecast for the heat cycle 3 held-out exam (City of Melbourne street sensors, halfpair vs night04), written 10 Dec
~3:55 PM ET before any Melbourne score exists. Basis = the heat thread's own score and pass rule: pooled raw sensor-hour
RMSE (K), pass = at least 0.05 K better and no window worse by more than 0.05 K.
Method: across the 7 DEV cities the pooled change (c3f - k050) follows the city's night bias before the fix (colder nights
gain more; Zurich, least cold, got worse). Line fit through those 7 cities, read at the one Australian analogue in hand
(Sydney halfpair night bias -0.54 K), with three spreads added: city scatter about the line, not knowing Melbourne's
night bias (DEV city spread), and the line itself (leave-one-city-out). Window clause: a city fails it when a window gets
worse by > 0.05 K, read off the same draws through the DEV night-window line.
python -m physics.sweep38.heat_exam -> results/physics/sweep38/heat_exam.json"""
import json, pathlib
import numpy as np, pandas as pd

T = "/mnt/project-files/heat-error-research/tables/"; OUT = pathlib.Path(__file__).resolve().parents[2] / "results/physics/sweep38/heat_exam.json"
r = lambda v: float(np.sqrt(np.mean(np.asarray(v, float) ** 2)))
SYD_NIGHT_BIAS = -0.54                                                         # heat thread, Sydney exam with halfpair

if __name__ == "__main__":
    k = pd.read_parquet(T + "p43_k050_sensorhour.parquet")[["site", "city", "time", "win", "e"]]; f = pd.read_parquet(T + "p43_c3f_sensorhour.parquet")[["site", "time", "e"]]
    d = k.merge(f, on=["site", "time"], suffixes=("", "_f")).dropna(subset=["e", "e_f"]); rows = []
    for c, x in d.groupby("city"):
        n = x[x.win == "night"]; rows.append(dict(city=c, night_bias=float(n.e.mean()), change=r(x.e_f) - r(x.e), worst_window=float(max(r(y.e_f) - r(y.e) for _, y in x.groupby("win")))))
    D = pd.DataFrame(rows); x, y, w = D.night_bias.values, D.change.values, D.worst_window.values
    b, a = np.polyfit(x, y, 1); res = y - (a + b * x); s_res = float(np.sqrt((res ** 2).sum() / (len(x) - 2))); bw, aw = np.polyfit(x, w, 1); s_w = float(np.sqrt(((w - (aw + bw * x)) ** 2).sum() / (len(x) - 2)))
    rng = np.random.default_rng(38); N = 20000; i = rng.integers(0, len(x), (N, len(x)))                      # resample cities for the line
    draws = np.empty(N); worst = np.empty(N)
    for j in range(N):
        xs, ys, ws = x[i[j]], y[i[j]], w[i[j]]
        if np.ptp(xs) < 0.3: draws[j] = np.nan; continue
        bb, aa = np.polyfit(xs, ys, 1); b2, a2 = np.polyfit(xs, ws, 1); nb = SYD_NIGHT_BIAS + rng.normal(0, x.std(ddof=1))
        draws[j] = aa + bb * nb + rng.normal(0, s_res); worst[j] = a2 + b2 * nb + rng.normal(0, s_w)
    ok = ~np.isnan(draws); draws, worst = draws[ok], worst[ok]
    R = dict(basis="pooled raw sensor-hour RMSE change, K (negative = night04 better)", dev=rows, slope=float(b), intercept=float(a), scatter=s_res, point=float(a + b * SYD_NIGHT_BIAS),
             lo=float(np.quantile(draws, 0.1)), hi=float(np.quantile(draws, 0.9)), p_gain_005=float((draws <= -0.05).mean()), p_window_ok=float((worst <= 0.05).mean()), p_pass=float(((draws <= -0.05) & (worst <= 0.05)).mean()))
    print(D.round(3).to_string(index=False)); print({k2: (round(v, 3) if isinstance(v, float) else v) for k2, v in R.items() if k2 != "dev"}); OUT.write_text(json.dumps(R, indent=1, default=float))

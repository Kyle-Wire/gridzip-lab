"""Forecast for the heat thread's BO sweep of GTOP_SCALE_NIGHT (0.2 to 0.7), written before the sweep (10 Dec ~3:20 PM ET).
Basis = the heat thread's own score: pooled 7-city sensor-hour RMSE (K). Response model, nothing tuned to an outcome of the
sweep: each sensor-hour moves linearly in the scale between the two runs already in hand, scale 1.0 (k050) and 0.4 (c3f):
e(s) = e_k050 + (e_c3f - e_k050) * (1 - s) / 0.6.  Linearity check on a third run: c3e (x0.5, all hours) dark-hour means.
python -m physics.sweep38.heat_gtop -> results/physics/sweep38/heat_gtop.json"""
import json, pathlib
import numpy as np, pandas as pd

T = "/mnt/project-files/heat-error-research/tables/"; OUT = pathlib.Path(__file__).resolve().parents[2] / "results/physics/sweep38/heat_gtop.json"
r = lambda v: float(np.sqrt(np.mean(np.asarray(v, float) ** 2)))

if __name__ == "__main__":
    k = pd.read_parquet(T + "p43_k050_sensorhour.parquet")[["site", "city", "time", "win", "e"]]; f = pd.read_parquet(T + "p43_c3f_sensorhour.parquet")[["site", "time", "e"]]; e5 = pd.read_parquet(T + "p43_c3e_sensorhour.parquet")[["site", "time", "e"]]
    d = k.merge(f, on=["site", "time"], suffixes=("", "_f")).merge(e5.rename(columns={"e": "e_e"}), on=["site", "time"]).dropna(subset=["e", "e_f", "e_e"]); d["dl"] = d.e_f - d.e
    nt = d.win == "night"; lin = dict(night_c3e_actual=float(d.e_e[nt].mean()), night_c3e_linear=float((d.e + d.dl * 0.5 / 0.6)[nt].mean()))
    cities = sorted(d.city.unique()); R = dict(basis="pooled sensor-hour RMSE, K", rmse_k050=r(d.e), rmse_c3f=r(d.e_f), linearity_check=lin, by_scale={}); rng = np.random.default_rng(38); G = np.round(np.arange(0.2, 0.71, 0.05), 2)
    es = {s: (d.e + d.dl * (1 - s) / 0.6).values for s in G}; cidx = {c: np.flatnonzero((d.city == c).values) for c in cities}; ef = d.e_f.values
    for s in G:
        wins = {w: r(es[s][(d.win == w).values]) - r(ef[(d.win == w).values]) for w in ("night", "morning", "afternoon", "evening")}
        R["by_scale"][float(s)] = dict(rmse=r(es[s]), gain_vs_c3f=r(ef) - r(es[s]), cities_better=int(sum(r(es[s][i]) < r(ef[i]) for i in cidx.values())), worst_window_change=float(max(wins.values())),
                                       night_mean=float(es[s][nt.values].mean()), evening_mean=float(es[s][(d.win == "evening").values].mean()))
    best = max(R["by_scale"], key=lambda s: R["by_scale"][s]["gain_vs_c3f"]); bs = []; pick = []
    for _ in range(400):                                                      # resample whole cities; the sweep's pick moves with them
        cs = rng.choice(cities, len(cities)); i = np.concatenate([cidx[c] for c in cs]); g = {s: r(ef[i]) - r(es[s][i]) for s in G}; b = max(g, key=g.get); bs.append(g[b]); pick.append(b)
    R["forecast"] = dict(best_scale=best, gain_vs_c3f=R["by_scale"][best]["gain_vs_c3f"], lo=float(np.quantile(bs, 0.1)), hi=float(np.quantile(bs, 0.9)), pick_lo=float(np.quantile(pick, 0.1)), pick_hi=float(np.quantile(pick, 0.9)), p_bar_005=float((np.array(bs) >= 0.05).mean()))
    print("RMSE k050", round(R["rmse_k050"], 4), "c3f", round(R["rmse_c3f"], 4), "linearity", lin)
    for s, v in R["by_scale"].items(): print(f"  scale {s:.2f}: RMSE {v['rmse']:.4f} gain vs c3f {v['gain_vs_c3f']:+.4f} cities better {v['cities_better']}/7 worst window {v['worst_window_change']:+.3f} night mean {v['night_mean']:+.2f} evening {v['evening_mean']:+.2f}")
    print("forecast", R["forecast"]); OUT.write_text(json.dumps(R, indent=1, default=float))

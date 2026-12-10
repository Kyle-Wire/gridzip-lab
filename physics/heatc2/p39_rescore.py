"""Protocol 39 fast loop: sensor-sun correction on the 13 spent street networks (fit odd days, score even days).
    python physics/heatc2/p39_rescore.py <rescore dir> <forcing dir> <out dir>"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
sys.path.insert(0, str(Path(__file__).parent)); from p39_shield import drivers, correct
src = open(Path(__file__).with_name("p31_research_terms.py")).read().split("rows, days = [], []")[0]
ns = {"__name__": "p39", "__file__": str(Path(__file__).with_name("p31_research_terms.py"))}; exec(src, ns)
R, out = Path(sys.argv[1]), Path(sys.argv[3]); out.mkdir(parents=True, exist_ok=True)
hl = pd.read_csv(R / "hyperlocal.csv", usecols=["Sensor.ID", "Install.Type"]).drop_duplicates("Sensor.ID")
mount = dict(zip(hl["Sensor.ID"].astype(str), hl["Install.Type"]))
rms = lambda A: float(np.sqrt(np.nanmean(np.square(A))))


def gains(dep, S, rows):
    day = S > 0.001; g = {}
    for s in dep.columns:
        d = dep[s].values; ok = np.isfinite(d) & rows
        if ok.sum() < 150: continue
        A = np.column_stack([day, ~day, S]).astype(float)[ok]; g[s] = np.linalg.lstsq(A, d[ok], rcond=None)[0][2]
    return pd.Series(g)


res, per_hour = {}, []
for city, la, lo, yr, M, O, io, om in ns["frames"]():
    f = ns["forcing"](la, lo, yr); idx = M.index
    off = (io - om).median(axis=1); E = M.add(off, axis=0).sub(O.reindex(idx))
    dep = E.sub(E.mean(axis=1), axis=0)
    S, U, T = (f[k].reindex(idx).values for k in ("S", "U", "T"))
    X, L = drivers(S, U, T); odd = (idx.dayofyear % 2 == 1); even = ~odd
    cor, C = correct(dep, X, L, odd)
    sun = even & (S > 300)
    r = dict(n_sensors=int(dep.shape[1]), mean_day_S=float(np.nanmean(S[S > 0.001 * 1000])),
             spread_before_K=rms(dep.values[even]), spread_after_K=rms(cor.values[even]),
             sun_spread_before_K=rms(dep.values[sun]), sun_spread_after_K=rms(cor.values[sun]),
             mean_change_K=float(np.nanmax(np.abs(cor.mean(axis=1) - dep.mean(axis=1)))), median_c=float(C.c.median()) if len(C) else None)
    r["spread_cut"] = 1 - r["spread_after_K"] / r["spread_before_K"]; r["sun_spread_cut"] = 1 - r["sun_spread_after_K"] / r["sun_spread_before_K"]
    if city.startswith("NYC"):
        Skw = np.nan_to_num(S) / 1000
        for tag, D in (("before", dep), ("after", cor)):
            g = gains(D, Skw, even); mt = pd.Series({s: mount.get(str(s)) for s in g.index})
            tr, po = g[mt == "Street Tree"], g[mt == "Light Pole"]
            r[f"tree_minus_pole_{tag}"] = float(tr.median() - po.median()); r[f"n_tree_pole"] = [int(len(tr)), int(len(po))]
        r["gap_shrink"] = 1 - abs(r["tree_minus_pole_after"]) / abs(r["tree_minus_pole_before"])
    res[city] = r; print(city, {k: (round(v, 3) if isinstance(v, float) else v) for k, v in r.items()}, flush=True)
nets = list(res)
sunny = sorted([c for c in nets if not c.startswith("NYC")], key=lambda c: -res[c]["mean_day_S"])[:2]
summ = dict(sunniest=sunny, networks_cut20=int(sum(res[c]["spread_cut"] >= 0.20 for c in nets)), n=len(nets),
            nyc_gap_shrink=[res[c]["gap_shrink"] for c in nets if c.startswith("NYC")],
            max_mean_change_K=max(res[c]["mean_change_K"] for c in nets))
summ["pass"] = bool(summ["networks_cut20"] >= 9 and all(g >= 0.7 for g in summ["nyc_gap_shrink"]) and summ["max_mean_change_K"] < 0.05)
res["_summary"] = summ
(out / "p39_rescore.json").write_text(json.dumps(res, indent=1)); print(json.dumps(summ, indent=1))

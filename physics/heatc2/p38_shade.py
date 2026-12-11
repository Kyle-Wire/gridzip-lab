"""Protocol 38 part A: is each sensor's sun response real (stored heat, lag, shade by mount) or a sensor error?
    python physics/heatc2/p38_shade.py <rescore dir> <forcing dir> <out dir>
Rows as p31_research_terms.frames(). Writes p38_shade.json and p38_sensors.parquet."""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
src = open(Path(__file__).with_name("p31_research_terms.py")).read().split("rows, days = [], []")[0]
ns = {"__name__": "p38", "__file__": __file__}; exec(src, ns)
R, out = Path(sys.argv[1]), Path(sys.argv[3]); out.mkdir(parents=True, exist_ok=True)
recs = []
for city, la, lo, yr, M, O, io, om in ns["frames"]():
    f = ns["forcing"](la, lo, yr); idx = M.index
    off = (io - om).median(axis=1); E = M.add(off, axis=0).sub(O.reindex(idx))
    dep = E.sub(E.mean(axis=1), axis=0)
    S = f["S"].reindex(idx).values / 1000.0; S2 = f["S"].shift(2).reindex(idx).values / 1000.0
    U = np.maximum(f["U"].reindex(idx).values, 0.5)
    day = S > 0.001
    # sunset / sunrise in hours: first dark hour after light, last dark hour before light
    since_set = np.full(len(idx), 99.0); to_rise = np.full(len(idx), 99.0); c = 99.0
    for i in range(len(idx)):
        c = 0.0 if (not day[i] and i > 0 and day[i - 1]) else (c + 1 if not day[i] else 99.0); since_set[i] = c
    c = 99.0
    for i in range(len(idx) - 1, -1, -1):
        c = 1.0 if (not day[i] and i < len(idx) - 1 and day[i + 1]) else (c + 1 if not day[i] else 99.0); to_rise[i] = c
    eve = (since_set >= 1) & (since_set <= 4); pre = (to_rise >= 1) & (to_rise <= 3)
    for s in dep.columns:
        d = dep[s].values; ok = np.isfinite(d) & np.isfinite(S2)
        if ok.sum() < 300: continue
        X = np.column_stack([day, ~day, S]).astype(float)[ok]; b = np.linalg.lstsq(X, d[ok], rcond=None)[0]
        X2 = np.column_stack([day, ~day, S, S2]).astype(float)[ok]; b2 = np.linalg.lstsq(X2, d[ok], rcond=None)[0]
        X3 = np.column_stack([day, ~day, S, S / U]).astype(float)[ok]; b3 = np.linalg.lstsq(X3, d[ok], rcond=None)[0]
        e_ = d[eve & ok]; p_ = d[pre & ok]
        recs.append(dict(city=city, site=str(s), g=b[2], g0=b2[2], g1=b2[3], gsu=b3[3], carry=np.nanmean(e_) - np.nanmean(p_),
                         day_off=b[0], night_off=b[1], n=int(ok.sum())))
T = pd.DataFrame(recs)
hl = pd.read_csv(R / "hyperlocal.csv", usecols=["Sensor.ID", "Install.Type"]).drop_duplicates("Sensor.ID")
mount = dict(zip(hl["Sensor.ID"].astype(str), hl["Install.Type"]))
T["mount"] = [mount.get(s) if c.startswith("NYC") else None for c, s in zip(T.city, T.site)]
T.to_parquet(out / "p38_sensors.parquet")
res = {"n_sensors": int(len(T))}
r, p = stats.spearmanr(T.g, T.carry); per = T.groupby("city").apply(lambda g: stats.spearmanr(g.g, g.carry)[0])
res["A1_carry"] = dict(spearman=float(r), p=float(p), by_network=per.round(3).to_dict(), positive=int((per > 0).sum()), n_net=int(len(per)),
                       passes=bool(r > 0.2 and (per > 0).sum() >= 9))
ratio = (T.g1 / T.g0).replace([np.inf, -np.inf], np.nan)
perr = T.groupby("city").apply(lambda g: float(np.nanmedian((g.g1 / g.g0).replace([np.inf, -np.inf], np.nan))))
res["A2_lag"] = dict(median_ratio=float(np.nanmedian(ratio)), by_network=perr.round(3).to_dict(), positive=int((perr > 0).sum()),
                     passes=bool(np.nanmedian(ratio) > 0.25 and (perr > 0).sum() >= 9))
ny = T[T.mount.notna()]
grp = {k: v.g.values for k, v in ny.groupby("mount")}
res["A3_mount"] = {k: dict(n=int(len(v)), median_g=float(np.median(v))) for k, v in grp.items()}
if "Street Tree" in grp and "Light Pole" in grp:
    u = stats.mannwhitneyu(grp["Street Tree"], grp["Light Pole"])
    dm = float(np.median(grp["Street Tree"]) - np.median(grp["Light Pole"]))
    res["A3_mount"]["tree_minus_pole"] = dm; res["A3_mount"]["p"] = float(u.pvalue); res["A3_mount"]["passes"] = bool(abs(dm) > 0.3 and u.pvalue < 0.01)
res["A4_wind"] = dict(median_abs_g=float(np.median(np.abs(T.g))), median_abs_gsu_scaled=float(np.median(np.abs(T.gsu)) / 3.0))
A1, A2 = res["A1_carry"]["passes"], res["A2_lag"]["passes"]
res["verdict"] = "mostly real sunlit microsites" if A1 and A2 else ("mostly sensor radiation error" if not (A1 or A2) else "mixed")
(out / "p38_shade.json").write_text(json.dumps(res, indent=1, default=str)); print(json.dumps(res, indent=1, default=str))

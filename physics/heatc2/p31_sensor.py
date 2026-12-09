"""Protocol 31 R4 (added after the budget showed per-sensor spread is the largest share; post hoc, spent data):
how much of each sensor's departure from its network's hourly mean is the sensor's own persistent character
(night offset, day offset, gain on sunlight S, gain on S/U = passive-shield exposure), learned on odd days and scored on
even days. Then the compressor (physlib) on a fixed 150k-row sample of even days with those learned columns as terms.
    python physics/heatc2/p31_sensor.py <rescore dir> <forcing dir> <out dir>"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
src = open(Path(__file__).with_name("p31_research_terms.py")).read().split("rows, days = [], []")[0]
ns = {"__name__": "p31s", "__file__": __file__}; exec(src, ns)
from physlib import engine as E, guards as Gd
from physlib.engine import Term
out = Path(sys.argv[3]); allr = []
for city, la, lo, yr, M, O, io, om in ns["frames"]():
    f = ns["forcing"](la, lo, yr); idx = M.index
    off = (io - om).median(axis=1); Er = M.add(off, axis=0).sub(O.reindex(idx))
    dep = Er.sub(Er.mean(axis=1), axis=0)                       # sensor departure from network-hour mean
    X = dep.stack().rename("y").reset_index(); X.columns = ["time", "site", "y"]
    S = f["S"].reindex(idx); U = np.maximum(f["U"].reindex(idx), 0.5)
    X["S"] = S.reindex(X.time).values / 1000.0; X["SU"] = (S / U).reindex(X.time).values / 1000.0
    X["day"] = (X.S > 0.001).astype(float); X["city"] = city
    X["odd"] = ((X.time + pd.to_timedelta(lo / 15, unit="h")).dt.dayofyear % 2).astype(bool)
    allr.append(X)
A = pd.concat(allr).dropna().reset_index(drop=True); A["key"] = A.city + ":" + A.site.astype(str)
cols = {"night_offset": lambda d: 1 - d.day, "day_offset": lambda d: d.day, "sun_gain": lambda d: d.S, "shield_gain": lambda d: d.SU}
tr = A[A.odd]; te = A[~A.odd].copy()
coef = {}
for k, g in tr.groupby("key"):
    Xk = np.column_stack([fn(g) for fn in cols.values()]); 
    if len(g) < 200: continue
    coef[k] = np.linalg.lstsq(Xk, g.y.values, rcond=None)[0]
te = te[te.key.isin(coef)].reset_index(drop=True)
Cm = np.vstack([coef[k] for k in te.key])
for j, nme in enumerate(cols):
    te["c_" + nme] = Cm[:, j] * cols[nme](te).values
res = {"n_test": int(len(te)), "sd_dep_K": float(te.y.std())}
steps = [["night_offset", "day_offset"], ["night_offset", "day_offset", "sun_gain"], ["night_offset", "day_offset", "sun_gain", "shield_gain"]]
for st in steps:
    pred = te[["c_" + s for s in st]].sum(axis=1); res["+".join(st)] = dict(sd_after=float((te.y - pred).std()),
        share_explained=float(1 - (te.y - pred).var() / te.y.var()))
print(json.dumps(res, indent=1), flush=True)
# compressor on a fixed sample (even days only), leave one network out
smp = te.sample(n=min(150000, len(te)), random_state=0).reset_index(drop=True)
ctx = {"c_" + k: smp["c_" + k].values for k in cols}
terms = [Term(k, "heat_c2", f"b · (sensor's odd-day {k})", "persistent per-sensor character", ("c_" + k,), (lambda kk: lambda c: c["c_" + kk])(k)) for k in cols]
nets = smp.city.values; folds = [(f"leave out {n}", np.where(nets != n)[0], np.where(nets == n)[0]) for n in sorted(set(nets))]
r = Gd.analyse(terms, ctx, smp.y.values, E.Grid(0.05, -15.0, 15.0), grammar=False, robust=True, folds=folds, neighbour=False, name="R4 sensor character")
res["compressor"] = dict(winner=r["winner"]["terms"], bits=r["winner"].get("bits_saved_per_reading"), transfers=r["transfers"],
                         holdout=[{k: h[k] for k in h if k in ("fold", "transfers", "bits_saved_per_reading")} for h in r["holdout"]])
# per-network share explained by the full set
res["by_network"] = {c: float(1 - (g.y - g[[f"c_{s}" for s in cols]].sum(axis=1)).var() / g.y.var()) for c, g in te.groupby("city")}
(out / "p31_sensor.json").write_text(json.dumps(res, indent=1, default=str)); print(json.dumps(res["compressor"], default=str)[:800])

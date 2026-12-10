"""Protocol 31 error budget: split HeatSim 0.7.0 sensor-hour street-air error (station level, centred obs) into
network level, network hour-of-day shape, network-mean weather (hour to hour), and per-sensor remainder.
    python physics/heatc2/p31_budget.py <rescore dir> <forcing dir> <out dir>
Same rows as p31_research_terms.frames(). Writes p31_budget.json."""
import json, sys, runpy
from pathlib import Path
import numpy as np, pandas as pd
sys.argv = sys.argv[:4]
src = open(Path(__file__).with_name("p31_research_terms.py")).read().split("rows, days = [], []")[0]
ns = {"__name__": "p31b", "__file__": __file__}; exec(src, ns)
parts = dict(level=[], shape=[], weather=[], sensor=[]); per = {}
for city, la, lo, yr, M, O, io, om in ns["frames"]():
    off = (io - om).median(axis=1); E = M.add(off, axis=0).sub(O.reindex(M.index)).stack().rename("e").reset_index()
    E.columns = ["time", "site", "e"]
    E["hl"] = ((E.time.dt.hour + lo / 15.0) % 24).astype(int)
    lev = E.e.mean(); nm = E.groupby("time").e.transform("mean"); sh = E.groupby("hl").e.transform("mean") - lev
    w = nm - lev - sh; s = E.e - nm
    per[city] = dict(n=len(E), rmse=float(np.sqrt((E.e ** 2).mean())), level=float(lev), shape_ms=float((sh ** 2).mean()),
                     weather_ms=float((w ** 2).mean()), sensor_ms=float((s ** 2).mean()))
tot = {k: sum(v[k + "_ms"] * v["n"] for v in per.values()) / sum(v["n"] for v in per.values()) for k in ("shape", "weather", "sensor")}
tot["level"] = sum(v["level"] ** 2 * v["n"] for v in per.values()) / sum(v["n"] for v in per.values())
Path(sys.argv[3], "p31_budget.json").write_text(json.dumps(dict(per_network=per, mean_square_K2=tot), indent=1))
print(json.dumps(tot, indent=1)); print({k: (round(v["rmse"], 2), round(v["level"], 2)) for k, v in per.items()})

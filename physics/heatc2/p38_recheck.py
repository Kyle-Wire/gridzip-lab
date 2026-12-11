"""Protocol 38 part B: Protocol 31's R1 and R3 searches again, with the clustered chance check (Protocol 37 U1c,
null_clusters = network). python physics/heatc2/p38_recheck.py <p31 out dir> <out dir>"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
from physlib import engine as E, guards as Gd
from physlib.terms import HEAT_C1, HEAT_C2
src, out = Path(sys.argv[1]), Path(sys.argv[2]); out.mkdir(parents=True, exist_ok=True)
G = E.Grid(0.05, -15.0, 15.0); res = {}
D = pd.read_parquet(src / "p31_rows.parquet"); DD = pd.read_parquet(src / "p31_days.parquet")
KEYS = ("op", "S", "dS", "U", "dT", "eve", "night", "hbl", "cloud", "qf", "hl", "Sdir", "Sdif", "ldgap", "sinb", "hw", "sm", "wet", "vpd", "wkend")
def folds(n): return [(f"leave out {c}", np.where(n != c)[0], np.where(n == c)[0]) for c in sorted(set(n))]
jobs = {
 "R1_A": (HEAT_C1 + HEAT_C2, {k: D[k].values.astype(float) for k in KEYS}, D.y1.values - D.groupby("city").y1.transform("mean").values, D.city.values),
 "R3": ([t for t in HEAT_C1 if t.name in ("operator", "sun", "calm", "sensor_rad")] + [t for t in HEAT_C2 if t.name != "ld_gap_night"],
        {k: DD[k].values.astype(float) for k in ("op", "S", "U", "Sdir", "Sdif", "ldgap", "sinb", "hw", "sm", "wet", "vpd", "wkend", "hbl", "night")},
        DD.y3.values - DD.groupby("city").y3.transform("mean").values, DD.city.values)}
for k, (lib, ctx, y, nets) in jobs.items():
    r = Gd.analyse(lib, ctx, y, G, grammar=False, robust=True, folds=folds(nets), null_N=19, null_clusters=nets, neighbour=False, name=k)
    r_old = Gd.analyse(lib, ctx, y, G, grammar=False, robust=True, folds=(), null_N=19, neighbour=False, name=k + " row-shuffle")
    res[k] = dict(winner=r["winner"]["terms"], transfer_folds=sum(1 for h in r["holdout"] if h["transfers"]), n_folds=len(r["holdout"]),
                  clustered_p=r["guards"]["null_bits_saved"]["p"], old_p=r_old["guards"]["null_bits_saved"]["p"])
    print(k, res[k], flush=True)
(out / "p38_recheck.json").write_text(json.dumps(res, indent=1, default=str))

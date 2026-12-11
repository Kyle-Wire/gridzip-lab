"""Protocol 38 part C, compressor step: read the residual of one BO run set (7 DEV cities) with HEAT_C1 + HEAT_C2 and
the clustered chance check. Rows built exactly as p31_research_terms (R1: network-mean street error per city-hour).
    python physics/heatc2/p38_compress.py <run dir> <rescore dir> <forcing dir> <out json>"""
import json, sys, tempfile, os
from pathlib import Path
import numpy as np, pandas as pd
run, R, FD, outj = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3]), Path(sys.argv[4])
# a rescore-shaped folder: phys_all_passing -> the run dir, obs_centered + hyperlocal from R (NYC absent -> skipped)
tmp = Path(tempfile.mkdtemp()); (tmp / "phys_all_passing").symlink_to(run.resolve()); (tmp / "obs_centered").symlink_to((R / "obs_centered").resolve())
(tmp / "hyperlocal.csv").write_text("a,b,c,d,e,f,g,h,i,j\n")
src = open(Path(__file__).with_name("p31_research_terms.py")).read()
src = src.split("rows, days = [], []")[0] + "rows, days = [], []" + src.split("rows, days = [], []")[1].split("D = pd.concat(rows)")[0]
src = src.replace("for yr in (2018, 2019):", "for yr in ():")
sys.argv = [sys.argv[0], str(tmp), str(FD), str(tmp / "o")]
ns = {"__name__": "p38c", "__file__": str(Path(__file__).with_name("p31_research_terms.py"))}; exec(src, ns)
from physlib import engine as E, guards as Gd
from physlib.terms import HEAT_C1, HEAT_C2
D = pd.concat(ns["rows"]).dropna().reset_index(drop=True)
KEYS = ("op", "S", "dS", "U", "dT", "eve", "night", "hbl", "cloud", "qf", "hl", "Sdir", "Sdif", "ldgap", "sinb", "hw", "sm", "wet", "vpd", "wkend")
ctx = {k: D[k].values.astype(float) for k in KEYS}; nets = D.city.values
y = D.y1.values - D.groupby("city").y1.transform("mean").values
folds = [(f"leave out {c}", np.where(nets != c)[0], np.where(nets == c)[0]) for c in sorted(set(nets))]
r = Gd.analyse(HEAT_C1 + HEAT_C2, ctx, y, E.Grid(0.05, -15.0, 15.0), grammar=False, robust=True, folds=folds, null_N=19,
               null_clusters=nets, neighbour=False, name=f"P38 compressor at {run.name}")
names = r["winner"]["terms"]
out = dict(run=str(run), n=int(len(D)), sd_K=float(np.std(y)), sd_after_K=float(r["sd_after"]) if r.get("sd_after") is not None else None,
           winner=names, transfer_folds=sum(1 for h in r["holdout"] if h["transfers"]), n_folds=len(r["holdout"]),
           clustered_p=r["guards"]["null_bits_saved"]["p"], ranked=r["ranked"][:10])
outj.write_text(json.dumps(out, indent=1, default=str)); print(json.dumps({k: out[k] for k in ("sd_K", "sd_after_K", "winner", "transfer_folds", "n_folds", "clustered_p")}, default=str))

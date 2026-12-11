"""Protocol 42: compressor on the slab-lag pair's (F3a) city-hour street error, with the pair's own shift as a term.
    python physics/heatc2/p42_compress.py <pair run dir> <off run dir> <rescore dir> <forcing dir> <out json>"""
import json, sys, tempfile
from pathlib import Path
import numpy as np, pandas as pd, xarray as xr
run, off, R, FD, outj = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3]), Path(sys.argv[4]), Path(sys.argv[5])


def street_with_level(d):
    out = {}
    for nc in sorted(d.glob("*_*.nc")):
        ds = xr.open_dataset(nc); city = ds.attrs["city"]
        m = ds.air_temperature.to_pandas(); mo = ds.open_site_temperature_unanchored.to_pandas()
        isd = pd.read_parquet(str(nc).replace(".nc", "_isd.parquet"))
        io = isd.pivot_table(index="time", columns="sid", values="T").reindex(m.index)
        io = io[[s for s in io.columns if "ISD_" + s in mo.columns]]
        lvl = (io - mo[["ISD_" + s for s in io.columns]].set_axis(io.columns, axis=1)).median(axis=1)
        out[city] = m.add(lvl, axis=0)
    return out


A, B = street_with_level(run), street_with_level(off)
ps = []
for c in A:
    cols = [s for s in A[c].columns if s in B[c].columns and not str(s).startswith("ISD_")]
    ps.append(pd.DataFrame(dict(city=c, time=A[c].index, pshift=(A[c][cols] - B[c][cols]).mean(axis=1).values)))
PS = pd.concat(ps)
tmp = Path(tempfile.mkdtemp()); (tmp / "phys_all_passing").symlink_to(run.resolve()); (tmp / "obs_centered").symlink_to((R / "obs_centered").resolve())
(tmp / "hyperlocal.csv").write_text("a,b,c,d,e,f,g,h,i,j\n")
src = open(Path(__file__).with_name("p31_research_terms.py")).read()
src = src.split("rows, days = [], []")[0] + "rows, days = [], []" + src.split("rows, days = [], []")[1].split("D = pd.concat(rows)")[0]
src = src.replace("for yr in (2018, 2019):", "for yr in ():")
sys.argv = [sys.argv[0], str(tmp), str(FD), str(tmp / "o")]
ns = {"__name__": "p42c", "__file__": str(Path(__file__).with_name("p31_research_terms.py"))}; exec(src, ns)
from physlib import engine as E, guards as Gd
from physlib.terms import HEAT_C1, HEAT_C2, HEAT_PAIR
D = pd.concat(ns["rows"]).dropna().merge(PS, on=["city", "time"], how="inner").reset_index(drop=True)
KEYS = ("op", "S", "dS", "U", "dT", "eve", "night", "hbl", "cloud", "qf", "hl", "Sdir", "Sdif", "ldgap", "sinb", "hw", "sm", "wet", "vpd", "wkend", "pshift")
ctx = {k: D[k].values.astype(float) for k in KEYS}; nets = D.city.values
y = D.y1.values - D.groupby("city").y1.transform("mean").values
folds = [(f"leave out {c}", np.where(nets != c)[0], np.where(nets == c)[0]) for c in sorted(set(nets))]
r = Gd.analyse(HEAT_C1 + HEAT_C2 + HEAT_PAIR, ctx, y, E.Grid(0.05, -15.0, 15.0), grammar=False, robust=True, folds=folds,
               null_N=19, null_clusters=nets, neighbour=False, name="P42 compressor on the pair")
names = r["winner"]["terms"]
# plain per-city slope of the error on the pair's shift (city-centred), as a readable check
slopes = {}
for c, g in D.assign(yc=y).groupby("city"):
    x = g.pshift - g.pshift.mean(); slopes[c] = float((x * g.yc).sum() / (x ** 2).sum())
mean_shift = PS.groupby("city").pshift.mean().to_dict()
out = dict(n=int(len(D)), sd_K=float(np.std(y)), sd_after_K=r.get("sd_after"), winner=names, coef=r["winner"].get("coef"),
           transfer_folds=sum(1 for h in r["holdout"] if h["transfers"]), n_folds=len(r["holdout"]),
           clustered_p=r["guards"]["null_bits_saved"]["p"], slope_on_pair_shift_by_city=slopes, mean_pair_shift_K=mean_shift,
           ranked=r["ranked"][:8])
out["lead"] = bool(any(n.startswith("pair_shift") for n in names) and out["transfer_folds"] >= 5 and out["clustered_p"] <= 0.05)
outj.write_text(json.dumps(out, indent=1, default=str))
print(json.dumps({k: out[k] for k in ("n", "sd_K", "winner", "coef", "transfer_folds", "clustered_p", "slope_on_pair_shift_by_city", "mean_pair_shift_K", "lead")}, indent=1, default=str))

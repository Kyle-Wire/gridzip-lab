"""Protocol 40: per-sensor fixed day/night offsets vs site features (compressor, leave-network-out, clustered null).
    python physics/heatc2/p40_compress.py <rescore dir> <forcing dir> <features parquet> <heatsim src> <out dir>"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
R, FD, FEAT, HS, OUT = map(Path, sys.argv[1:6]); OUT.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(HS))
from heatsim.inputs import Domain
src = open(Path(__file__).with_name("p31_research_terms.py")).read().split("rows, days = [], []")[0]
sys.argv = [sys.argv[0], str(R), str(FD), str(OUT / "scratch")]
ns = {"__name__": "p40", "__file__": str(Path(__file__).with_name("p31_research_terms.py"))}; exec(src, ns)
from physlib import engine as E, guards as Gd
from physlib.terms import HEAT_SITE, HEAT_SITE_CELL

# 1. per-sensor offsets
recs = []
for city, la, lo, yr, M, O, io, om in ns["frames"]():
    f = ns["forcing"](la, lo, yr); idx = M.index
    off = (io - om).median(axis=1); Er = M.add(off, axis=0).sub(O.reindex(idx)); dep = Er.sub(Er.mean(axis=1), axis=0)
    S = np.nan_to_num(f["S"].reindex(idx).values) / 1000.0; day = S > 0.001
    for s in dep.columns:
        d = dep[s].values; ok = np.isfinite(d)
        if ok.sum() < 200: continue
        A = np.column_stack([day, ~day, S]).astype(float)[ok]; b = np.linalg.lstsq(A, d[ok], rcond=None)[0]
        recs.append(dict(city=city, site=str(s), a_day=b[0], a_night=b[1], c=b[2], n=int(ok.sum()), clat=la, clon=lo))
Y = pd.DataFrame(recs)
F = pd.read_parquet(FEAT); F["site"] = F.site.astype(str)
D = Y.merge(F, on=["city", "site"], how="inner")
# 2. HeatSim's own 300 m cell values (European cities: layer files present)
D["tree_cell"] = D["built_cell"] = D["bh_cell"] = np.nan
for city, g in D.groupby("city"):
    import glob
    cand = sorted(glob.glob(f"/home/user/hcache/layers/{g.clat.iloc[0]:.4f}_{g.clon.iloc[0]:.4f}_*_300.npz"))
    if not cand: continue
    size = float(Path(cand[0]).name.split("_")[2]); z = np.load(cand[0])
    dom = Domain(g.clat.iloc[0], g.clon.iloc[0], size, 300.0); k = dom.cell(g.lon.values, g.lat.values)
    for col, key in (("tree_cell", "tree"), ("built_cell", "builtwc"), ("bh_cell", "bh")):
        a = z[key].ravel(); D.loc[g.index, col] = np.where(k >= 0, a[np.clip(k, 0, None)], np.nan)
D.to_parquet(OUT / "p40_rows.parquet")
print(D.groupby("city").agg(n=("site", "size"), sd_day=("a_day", "std"), sd_night=("a_night", "std"), tree_cell=("tree_cell", "mean")).round(3))


def search(terms, rows, target, tag):
    d = rows.reset_index(drop=True); nets = d.city.values
    y = (d[target] - d.groupby("city")[target].transform("mean")).values
    keys = sorted({k for t in terms for k in t.needs})
    ctx = {k: d[k].values.astype(float) for k in keys}
    folds = [(f"leave out {c}", np.where(nets != c)[0], np.where(nets == c)[0]) for c in sorted(set(nets))]
    r = Gd.analyse(terms, ctx, y, E.Grid(0.02, -8.0, 8.0), grammar=False, robust=True, folds=folds, null_N=19,
                   null_clusters=nets, neighbour=False, name=f"P40 {tag}")
    names = r["winner"]["terms"]
    # held-out spread cut: plain least squares on the named terms, fit without the network, applied to it
    cuts = {}
    if names:
        built = {t.name: t for t in terms}
        X = np.column_stack([built[t].build(ctx) for t in names] + [np.ones(len(y))])
        for c in sorted(set(nets)):
            tr, te = nets != c, nets == c
            b = np.linalg.lstsq(X[tr], y[tr], rcond=None)[0]; res = y[te] - X[te] @ b; res -= res.mean()
            cuts[c] = float(1 - np.sqrt(np.mean(res ** 2)) / np.std(y[te]))
    coef = r["winner"].get("coef", {})
    out = dict(tag=tag, n=int(len(y)), n_net=int(len(set(nets))), sd_K=float(np.std(y)), winner=names, coef=coef,
               transfer=sum(1 for h in r["holdout"] if h["transfers"]), n_folds=len(r["holdout"]),
               clustered_p=r["guards"]["null_bits_saved"]["p"], heldout_cut=cuts,
               median_cut=float(np.median(list(cuts.values()))) if cuts else 0.0, ranked=r["ranked"][:6])
    need = 7 if out["n_net"] == 9 else 5
    out["passes"] = bool(names and out["transfer"] >= need and out["clustered_p"] <= 0.05 and out["median_cut"] >= 0.15)
    print(tag, {k: out[k] for k in ("n", "sd_K", "winner", "transfer", "n_folds", "clustered_p", "median_cut", "passes")}, flush=True)
    return out


res = {}
for tgt in ("a_day", "a_night"):
    res[f"all9_{tgt}"] = search(HEAT_SITE, D, tgt, f"9 networks, {tgt}")
    res[f"eu7_{tgt}"] = search(HEAT_SITE + HEAT_SITE_CELL, D[D.tree_cell.notna()], tgt, f"7 European networks with cell terms, {tgt}")
(OUT / "p40_compress.json").write_text(json.dumps(res, indent=1, default=str))

"""Protocol 44N: is the tree miss a crown-size effect that is the same everywhere, or a place effect?
Omission by reference crown size class per place, and the place score the size mix alone would predict.
Usage: python -m physics.nature44.sizeclass <nature data dir> <out.json>"""
import json, sys
from multiprocessing import Pool
import numpy as np
from scipy import ndimage as ndi
from physics.nature44.table import META, D

EDGES = [0, 25, 100, 400, 1600, 1e12]      # crown patch area, m2
HED = [4, 6, 8, 12, 20, 99]


def place(site):
    pre, run = META[site][:2]; d = f"{D}/{pre}_{site}"
    lab = np.load(f"{d}/lab_v5.npy"); ok = (lab < 6) & np.load(f"{d}/tm7.npy"); h = np.nan_to_num(np.load(f"{d}/h_v5.npy").astype(np.float32))
    pred = np.load(f"{D}/r2/{run}_{site}__{pre}_{site}_pred.npy"); rt = (lab == 3) & ok; pt = (pred == 3) & ok
    cc, n = ndi.label(rt); area = np.r_[0, ndi.sum(rt, cc, np.arange(1, n + 1))] * 0.36; a = area[cc]
    ph = np.r_[0, ndi.maximum(h, cc, np.arange(1, n + 1))][cc] if n else h * 0      # crown patch top height
    o = {"tree_cells": int(rt.sum()), "by_size": [], "by_top": [], "size_x_top": []}
    for lo, hi in zip(EDGES[:-1], EDGES[1:]):
        m = rt & (a >= lo) & (a < hi); o["by_size"].append({"share": float(m.sum() / max(rt.sum(), 1)), "found": float((m & pt).sum() / max(m.sum(), 1))})
        o["size_x_top"].append([[int(mm.sum()), int((mm & pt).sum())] for mm in [(m & (ph >= a_) & (ph < b_)) for a_, b_ in zip(HED[:-1], HED[1:])]])
    for lo, hi in zip(HED[:-1], HED[1:]):
        m = rt & (ph >= lo) & (ph < hi); o["by_top"].append({"share": float(m.sum() / max(rt.sum(), 1)), "found": float((m & pt).sum() / max(m.sum(), 1))})
    o["recall"] = float((rt & pt).sum() / max(rt.sum(), 1)); o["precision"] = float((rt & pt).sum() / max(pt.sum(), 1)); o["iou"] = float((rt & pt).sum() / max((rt | pt).sum(), 1))
    return site, o


if __name__ == "__main__":
    with Pool(4) as po: R = dict(po.map(place, list(META)))
    # recall the size x top-height mix alone predicts, using the pooled found-rate of the OTHER places per cell
    for s in R:
        num = np.zeros((5, 5)); den = np.zeros((5, 5))
        for t in R:
            if t != s: x = np.array(R[t]["size_x_top"], float); den += x[..., 0]; num += x[..., 1]
        rate = num / np.maximum(den, 1); mine = np.array(R[s]["size_x_top"], float)[..., 0]
        R[s]["recall_from_mix"] = float((rate * mine).sum() / max(mine.sum(), 1))
    json.dump(R, open(sys.argv[2], "w"), indent=1)
    print("%-16s iou  recall mix-pred prec | found by size <25 25-100 100-400 400-1600 >1600 m2 | share of tree cells by size" % "place")
    for s, o in sorted(R.items(), key=lambda kv: -kv[1]["iou"]):
        print("%-16s %.2f %.2f   %.2f     %.2f |" % (s, o["iou"], o["recall"], o["recall_from_mix"], o["precision"]), " ".join("%.2f" % b["found"] for b in o["by_size"]), "|", " ".join("%.2f" % b["share"] for b in o["by_size"]), "| top", " ".join("%.2f" % b["found"] for b in o["by_top"]))
    r = np.array([o["recall"] for o in R.values()]); m = np.array([o["recall_from_mix"] for o in R.values()])
    from scipy.stats import spearmanr
    print("place recall vs mix-predicted recall: rho %.2f p %.3f; share of between-place recall variance explained %.2f" % (*spearmanr(r, m), 1 - ((r - m) ** 2).sum() / ((r - r.mean()) ** 2).sum()))

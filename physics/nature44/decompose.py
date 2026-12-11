"""Protocol 44N follow-up to what the screen named (crown edge, short trees, tree share): where do the tree errors sit?
Usage: python -m physics.nature44.decompose <nature data dir> <out.json>"""
import json, sys
from multiprocessing import Pool
import numpy as np
from scipy import ndimage as ndi
from physics.nature44.table import META, D

OUT = sys.argv[2]


def iou(a, b, ok): return float((a & b & ok).sum() / max(((a | b) & ok).sum(), 1))


def place(site):
    pre, run = META[site][:2]; d = f"{D}/{pre}_{site}"
    lab = np.load(f"{d}/lab_v5.npy"); h = np.nan_to_num(np.load(f"{d}/h_v5.npy").astype(np.float32)); ok = (lab < 6) & np.load(f"{d}/tm7.npy")
    pred = np.load(f"{D}/r2/{run}_{site}__{pre}_{site}_pred.npy"); rt = lab == 3; pt = pred == 3
    o = {"iou": iou(rt, pt, ok)}
    for k in (1, 2, 3):      # ignore a band of k cells either side of the reference crown boundary
        band = ndi.binary_dilation(rt, iterations=k) & ~ndi.binary_erosion(rt, iterations=k); o[f"iou_band{k}"] = iou(rt, pt, ok & ~band)
    best = (0, 0, o["iou"])
    for dr in range(-4, 5):
        for dc in range(-4, 5):
            v = iou(rt, np.roll(np.roll(pt, dr, 0), dc, 1), ok)
            if v > best[2]: best = (dr, dc, v)
    o["best_shift"] = best[:2]; o["iou_shifted"] = best[2]
    # omission: edge band, whole crowns missed, partly missed
    om = rt & ~pt & ok; band2 = rt & ~ndi.binary_erosion(rt, iterations=2)
    cc, n = ndi.label(rt); idx = np.arange(1, n + 1); size = ndi.sum(rt & ok, cc, idx); hit = ndi.sum(rt & pt & ok, cc, idx)
    frac = hit / np.maximum(size, 1); whole = np.r_[False, frac < 0.2][cc]; small = np.r_[False, size < 70][cc]      # 70 cells = 25 m2
    T = max(int((rt & ok).sum()), 1); O = max(int(om.sum()), 1)
    o.update(omit=float(om.sum() / T), omit_whole_crown=float((om & whole).sum() / O), omit_edge=float((om & ~whole & band2).sum() / O),
             omit_inside=float((om & ~whole & ~band2).sum() / O), tree_in_small_crowns=float((rt & ok & small).sum() / T),
             crowns_missed_share=float((frac < 0.2).sum() / max(n, 1)), n_crowns=int(n))
    o["omit_by_h"] = {f"{a}-{b}": float((om & (h >= a) & (h < b)).sum() / max((rt & ok & (h >= a) & (h < b)).sum(), 1)) for a, b in [(4, 6), (6, 8), (8, 12), (12, 20), (20, 99)]}
    o["tree_by_h"] = {f"{a}-{b}": float((rt & ok & (h >= a) & (h < b)).sum() / T) for a, b in [(4, 6), (6, 8), (8, 12), (12, 20), (20, 99)]}
    cm = pt & ~rt & ok; C = max(int(cm.sum()), 1); P = max(int((pt & ok).sum()), 1); near = ndi.binary_dilation(rt, iterations=2)
    o.update(commit=float(cm.sum() / P), commit_edge=float((cm & near).sum() / C), commit_h2to4=float((cm & ~near & (h >= 2) & (h < 4)).sum() / C),
             commit_h1to2=float((cm & ~near & (h >= 1) & (h < 2)).sum() / C), commit_ground=float((cm & ~near & (h < 1)).sum() / C),
             commit_roof=float((cm & ~near & (lab == 1)).sum() / C))
    # the same score if "tree" meant >= 3 m or >= 2 m, and if errors within 4 +/- 1.5 m did not count
    plant = (lab >= 3) & (lab <= 5)
    for cut in (2, 3, 6):
        o[f"iou_cut{cut}"] = iou(plant & (h >= cut), pt, ok)
    amb = plant & (h >= 2.5) & (h < 5.5); o["iou_no_ambiguous"] = iou(rt, pt, ok & ~amb)
    print(site, {k: (round(v, 3) if isinstance(v, float) else v) for k, v in o.items() if not isinstance(v, dict)}, flush=True)
    return site, o


if __name__ == "__main__":
    with Pool(4) as po: res = dict(po.map(place, list(META)))
    json.dump(res, open(OUT, "w"), indent=1)

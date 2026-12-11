"""Protocol 44N: build the nature error table. One row per 150 m block of 14 never-trained-on places.
Usage: python -m physics.nature44.table <nature data dir> <out.json>   (run from the repo root)"""
import json, math, sys, os, datetime as dt
from multiprocessing import Pool
import numpy as np
from scipy.ndimage import uniform_filter
from physlib import nature_terms as nt

D = sys.argv[1]; OUT = sys.argv[2]; B = 250
META = {  # site: (dir, pred, lon, lat, photo date, lidar date, points per m2). From wide_index / hard_index on THE-COW.
 "bozeman_mt": ("w", "r7x", -111.05, 45.67, "2025-09-01", "2021-09-14", 7.29), "dallas_tx": ("w", "r7x", -96.79, 32.86, "2024-11-09", "2019-04-22", 6.94),
 "jacksonville_fl": ("w", "r7x", -81.60, 30.24, "2025-10-20", "2018-12-07", 24.28), "madison_wi": ("w", "r7x", -89.43, 43.07, "2024-10-09", "2017-03-22", 7.35),
 "pittsburgh_pa": ("w", "r7x", -79.92, 40.44, "2022-05-09", "2019-11-26", 5.75), "spokane_wa": ("w", "r7x", -117.40, 47.63, "2023-07-01", "2022-04-06", 15.3),
 "lascruces_nm": ("h", "r8", -106.76, 32.32, "2024-05-12", "2019-02-15", 5.06), "yuma_az": ("h", "r8", -114.62, 32.70, "2025-07-27", "2019-09-29", 12.49),
 "lakehavasu_az": ("h", "r8", -114.32, 34.48, "2025-06-21", "2023-03-16", 14.16), "champaign_il": ("h", "r8", -88.31, 40.08, "2025-09-14", "2019-04-16", 17.4),
 "siouxfalls_sd": ("h", "r8", -96.77, 43.48, "2025-07-28", "2020-12-20", 7.33), "flagstaff_az": ("h", "r8", -111.63, 35.20, "2025-06-18", "2019-08-18", 17.83),
 "coeurdalene_id": ("h", "r8", -116.77, 47.70, "2025-08-22", "2019-11-28", 13.23), "kalispell_mt": ("h", "r8", -114.33, 48.21, "2025-08-25", "2021-09-30", 5.58)}
TRAIN_LL = {"newton_ma": (-71.23, 42.35), "westhartford_ct": (-72.72, 41.77), "amherst_ny": (-78.8, 42.96), "burlington_vt": (-73.18, 44.46), "savannah_ga": (-81.11, 32.03),
 "birmingham_al": (-86.75, 33.48), "nashville_tn": (-86.82, 36.11), "neworleans_la": (-90.1, 29.95), "houston_tx": (-95.43, 29.74), "columbus_oh": (-83.03, 40.03),
 "kansascity_mo": (-94.61, 39.0), "fargo_nd": (-96.8, 46.85), "albuquerque_nm": (-106.6, 35.12), "lasvegas_nv": (-115.27, 36.17), "fresno_ca": (-119.78, 36.82),
 "losangeles_ca": (-118.4, 34.07), "sandiego_ca": (-117.1, 32.8), "sanjose_ca": (-121.92, 37.28), "cheyenne_wy": (-104.8, 41.14), "tampa_fl": (-82.49, 27.93), "stlouis_mo": (-90.33, 38.65),
 "philadelphia": (-75.16, 39.95), "lancaster": (-76.31, 40.04), "atlanta": (-84.39, 33.75), "seattle": (-122.33, 47.61), "phoenix": (-112.07, 33.45), "portland": (-122.68, 45.52),
 "tucson": (-110.97, 32.22), "ames": (-93.62, 42.03), "denver": (-104.99, 39.74), "minneapolis": (-93.27, 44.98)}


def band_stats(path):
    a = np.load(path, mmap_mode="r")[:, ::7, ::7].astype(np.float32)
    return [float(a[i].mean()) for i in range(4)] + [float(a[i].std()) for i in range(4)]


def place(site):
    pre, run, lon, lat, pd_, ld, ppm = META[site]; d = f"{D}/{pre}_{site}"
    naip = np.load(f"{d}/naip.npy"); ndvi = np.load(f"{d}/ndvi.npy").astype(np.float32); lab = np.load(f"{d}/lab_v5.npy")
    h = np.nan_to_num(np.load(f"{d}/h_v5.npy").astype(np.float32)); tm = np.load(f"{d}/tm7.npy")
    pred = np.load(f"{D}/r2/{run}_{site}__{pre}_{site}_pred.npy")
    bright = naip[:3].astype(np.float32).mean(0)
    az, el, fit, far = nt.sun_from_shadows(bright[::3, ::3], h[::3, ::3], 1.8)
    az2, el2, fit2, _ = nt.sun_from_shadows(bright[::3, ::3], h[::3, ::3], 1.8, azs=range(az - 8, az + 9, 4), els=range(max(el - 4, 15), el + 5, 2))
    shadow = nt.cast_shadow(h[::2, ::2], az2, el2, 1.2).repeat(2, 0).repeat(2, 1)[:h.shape[0], :h.shape[1]]
    nir = naip[3].astype(np.float32); m = uniform_filter(nir, 5); tex = np.sqrt(np.maximum(uniform_filter(nir * nir, 5) - m * m, 0))
    p = dt.date.fromisoformat(pd_); l = dt.date.fromisoformat(ld)
    pl = {"lat": lat, "doy_from_solstice": abs(p.timetuple().tm_yday - 172), "lidar_leafoff": float(l.month in (11, 12, 1, 2, 3, 4)),
          "gap_years": (p - l).days / 365.25, "lidar_density": ppm, "sun_el": el2, "sun_az": az2, "shadow_fit": fit2,
          "train_dist_km": min(nt.km((lon, lat), v) for v in TRAIN_LL.values())}
    rows = []; H, W = lab.shape
    for r in range(0, H - B + 1, B):
        for c in range(0, W - B + 1, B):
            s = (slice(r, r + B), slice(c, c + B)); L = lab[s]; ok = (L < 6) & tm[s]
            if ok.mean() < 0.9: continue
            P = pred[s]; rt = (L == 3) & ok; pt = (P == 3) & ok; n = ok.sum(); uni = (rt | pt).sum()
            row = {"place": site, "r": r, "c": c, "ref_tree": float(rt.sum() / n), "pred_tree": float(pt.sum() / n),
                   "signed": float(100 * (pt.sum() - rt.sum()) / n),
                   "miss": float(1 - (rt & pt).sum() / uni) if uni >= 0.02 * n else None,
                   "omit": float((rt & ~pt).sum() / rt.sum()) if rt.sum() >= 300 else None,
                   "commit": float((pt & ~rt).sum() / pt.sum()) if pt.sum() >= 300 else None,
                   "omit_to_low": float((rt & (P == 5)).sum() / rt.sum()) if rt.sum() >= 300 else None,
                   "commit_from_low": float((pt & (L == 5)).sum() / pt.sum()) if pt.sum() >= 300 else None}
            row.update(nt.block_terms(naip[(slice(None),) + s], ndvi[s], np.where(ok, L, 255), h[s], shadow[s], el2, tex[s])); row.update(pl)
            rows.append(row)
    print(site, "sun az %d el %d fit %.3f (coarse %.3f, far %.3f)" % (az2, el2, fit2, fit, far), len(rows), "blocks", flush=True)
    return site, rows, band_stats(f"{d}/naip.npy"), {"az": az2, "el": el2, "fit": fit2, "far": far}


if __name__ == "__main__":
    tr = [t.strip().replace("../data/", "") for t in open(f"{D}/r7_train.txt").read().split(",") if t.strip()]
    with Pool(4) as po:
        res = po.map(place, list(META)); ts = po.map(band_stats, [f"{D}/{t}/naip.npy" for t in tr if os.path.exists(f"{D}/{t}/naip.npy")])
    rows = []; sun = {}
    for site, rr, bs, su in res:
        cd = nt.colour_dist(bs, ts); sun[site] = su
        for x in rr: x["colour_dist"] = cd
        rows += rr
    json.dump({"what": "Protocol 44N nature error table", "block_m": 150, "n_train_places": len(ts), "sun": sun, "tags": nt.TAGS, "rows": rows}, open(OUT, "w"))
    print(len(rows), "rows")

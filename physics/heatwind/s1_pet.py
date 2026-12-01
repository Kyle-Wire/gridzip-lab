"""Protocol 21, S1: PET on the South Street block with HeatSim's one-wind rule vs WindSim's 2 m street wind.

Inputs (staged from THE-COW, not committed): HeatSim 0.7.0 street file street_2025-07-29.nc and WindSim LBM
fields for the same block. Needs HeatSim on the path (heatsim.pet). CPU, about a minute.
    python physics/heatwind/s1_pet.py <runs dir> <out dir>
"""
import json, math, sys
from pathlib import Path
import numpy as np, xarray as xr
from heatsim.pet import pet

runs, out = Path(sys.argv[1]), Path(sys.argv[2]); out.mkdir(parents=True, exist_ok=True)
S = xr.open_dataset(runs / "heatsim/street_2025-07-29.nc")
lon, lat = S.lon.values, S.lat.values
bh, ch = S.building_height.values, S.canopy_height.values
open_ = bh <= 0.5
WS = runs / "windsim/places/south-street"
LON0, LAT0 = -75.15575, 39.942257
KK = 111_320.0


def ratio_map(npz, centre=(LON0, LAT0)):
    z = np.load(npz); u = z["u"]; x0, y0, dx, ex, ey = (float(z[k]) for k in ("x0", "y0", "dx", "ex", "ey"))
    sol = z["solid"][:, :, 0].astype(bool)
    e = (lon - centre[0]) * KK * math.cos(math.radians(centre[1])); n = (lat - centre[1]) * KK
    lx, ly = ex * e + ey * n, -ey * e + ex * n
    ii, jj = np.floor((lx - x0) / dx).astype(int), np.floor((ly - y0) / dx).astype(int)
    ok = (ii >= 0) & (ii < u.shape[0]) & (jj >= 0) & (jj < u.shape[1])
    r = np.full(lon.shape, np.nan)
    a, b = u[ii[ok], jj[ok], 0, 0], u[ii[ok], jj[ok], 0, 1]
    v = np.hypot(a, b); v[sol[ii[ok], jj[ok]]] = np.nan
    r[ok] = v
    return r


maps = {}
bj = json.loads((WS / "block3d/transfer/run.json").read_text())
maps["025"] = ratio_map(WS / "block3d/transfer/block3d-wind-2m.npz", tuple(bj["centre_lonlat"]))
for d in ("000p0", "045p0", "270p0", "315p0"):
    p = WS / f"winter/dir_{d}/fields.npz"
    if p.exists():
        maps[d[:3]] = ratio_map(p)
cover = {k: float(np.mean(np.isfinite(v) & open_)) / float(np.mean(open_)) for k, v in maps.items()}
# common footprint: pixels every map covers (the winter runs have a 260 m focus box)
stack = np.stack(list(maps.values()))
common = np.all(np.isfinite(stack), 0) & open_
med = np.nanmedian(stack, 0)


def pclass(p):
    edges = [-1e9, 4, 8, 13, 18, 23, 29, 35, 41, 1e9]
    return np.digitize(p, edges)


rows = {}
res = {"cover_share_of_open_pixels": cover, "n_common_open": int(common.sum()), "times": []}
for t in range(S.sizes["time"]):
    ta = float(S.air_temperature[t]); rh = float(S.relative_humidity[t]); w0 = float(S.wind_speed[t])
    U10 = w0 / 0.4
    tm = S.tmrt.values[t]
    base = pet(ta, tm[common], w0, rh=rh)
    variants = {"heatsim_rule": np.full(common.sum(), w0)}
    for k, r in maps.items():
        variants[f"windsim_{k}"] = np.maximum(r[common] * U10, 0.1)
    variants["windsim_median"] = np.maximum(med[common] * U10, 0.1)
    variants["windsim_median_div1.3"] = np.maximum(med[common] / 1.3 * U10, 0.1)
    variants["windsim_median_floor0.5"] = np.maximum(med[common] * U10, 0.5)
    tr = {"time_utc": str(S.time.values[t])[:16], "ta": ta, "rh": rh, "U10": U10, "wind_rule": w0, "v": {}}
    for k, v in variants.items():
        p = pet(ta, tm[common], v, rh=rh); d = p - base
        sun = S.shadow_fraction.values[t][common] < 0.5
        tr["v"][k] = dict(wind_p10_50_90=np.percentile(v, [10, 50, 90]).round(3).tolist(),
                         dpet_p10_50_90=np.percentile(d, [10, 50, 90]).round(2).tolist(),
                         abs_dpet_median=float(np.median(np.abs(d))), share_class_change=float(np.mean(pclass(p) != pclass(base))),
                         dpet_sun_median=float(np.median(d[sun])) if sun.any() else None,
                         dpet_shade_median=float(np.median(d[~sun])) if (~sun).any() else None)
        if k in ("windsim_median", "windsim_median_div1.3"):
            full = np.full(lon.shape, np.nan); full[common] = d; rows[(t, k)] = full
    res["times"].append(tr)
np.savez_compressed(out / "s1_maps.npz", **{f"t{t}_{k}": v for (t, k), v in rows.items()}, median_ratio=med, common=common,
                    building_height=bh, canopy_height=ch, tmrt=S.tmrt.values, shadow=S.shadow_fraction.values)
(out / "s1_pet.json").write_text(json.dumps(res, indent=1))
for tr in res["times"]:
    print(tr["time_utc"], "U10", round(tr["U10"], 2))
    for k, v in tr["v"].items():
        print(f"  {k:26s} wind {v['wind_p10_50_90']}  dPET {v['dpet_p10_50_90']}  |d|med {v['abs_dpet_median']:.2f}  class {v['share_class_change']:.2f}  sun {v['dpet_sun_median']}  shade {v['dpet_shade_median']}")
print("cover", cover, "common", res["n_common_open"])

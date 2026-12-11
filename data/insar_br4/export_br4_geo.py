"""Points table of BR4-A1 (Seattle / Puget Sound) from the KEPT geocoded files, laid out as
data/insar_lb/br2_a_points.npz, with every key gridzip-lab physics/ground_triage26.py load_site() reads.

python -I export_br4_geo.py <kept dir> <out dir> [--max-mb 40]

Read only on ~/insar_projects/_kept/br4_seattle_A1. The radar-coordinate files export_sea.py reads were deleted
with the project folder (8 Dec 2026); this reads the geo grid instead:
  rate_mm_yr          mintpy/geo/geo_velocity.h5 'velocity' x 1000 (LOS, mm/yr, the run's reference)
  temporal_coherence  mintpy/geo/geo_temporalCoherence.h5
  series_0p1mm        mintpy/geo/geo_timeseries_HRRR_demErr.h5 x 10000 (0.1 mm, int16, -32767 = no data)
  bridged             mintpy/geo/geo_bridged.h5 'region' > 0 or == -2 (analysis/bridged.py)
  stated_sigma_mm_yr  deliverables/los_velocity_uncertainty_1sigma_EMPIRICAL_mm_per_yr.tif (the product's own)
  geometry            mintpy/geo/geo_geometryRadar.h5 (height, incidence)
Station series, exactly as export_sea.py takes them (no reconstruction): validation_epochs.csv of the harness
(validation/protocol_BR4_BR4-A): station_harness_radar_mm = insar_los_mm (the harness's reading of reliable cells
within the graded 100 m radius, per date), station_gnss_los_mm = gnss_los_mm (the harness's GNSS LOS on the radar
dates, NGL tenv3 with its steps as the harness applied them). station_radar_mean_200m_mm = the mean of the series
over valid cells within 200 m, per date (as export_sea.py).
Points: every valid cell (finite rate, rate != 0, finite coherence) within 2 km of a station, plus 40,000 random
others (seed 20261130). The geo grid is finer than the radar looks (about 12.6 x 15 m against ~25 x 42 m), so
neighbouring geo cells repeat a radar cell; if the file would pass --max-mb, the 2 km cells are thinned to every
2nd row and column (said in the meta file).
"""
import argparse
import csv
import json
from pathlib import Path

import h5py
import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument("kept", type=Path)
ap.add_argument("out", type=Path)
ap.add_argument("--max-mb", type=float, default=40.0)
ap.add_argument("--n-random", type=int, default=40000)
a = ap.parse_args()
K, OUT = a.kept, a.out
OUT.mkdir(parents=True, exist_ok=True)
G = K / "mintpy/geo"
VD = K / "validation/protocol_BR4_BR4-A"
rng = np.random.default_rng(20261130)
k = 111320.0

with h5py.File(G / "geo_velocity.h5", "r") as h:
    vel = h["velocity"][()] * 1000.0
    at = dict(h.attrs)
x0, dx, y0, dy = (float(at[q]) for q in ("X_FIRST", "X_STEP", "Y_FIRST", "Y_STEP"))
ny, nx = vel.shape
with h5py.File(G / "geo_temporalCoherence.h5", "r") as h:
    tcoh = h["temporalCoherence"][()]
with h5py.File(G / "geo_bridged.h5", "r") as h:
    breg = h["region"][()]
bridged = (breg > 0) | (breg == -2)
with h5py.File(G / "geo_geometryRadar.h5", "r") as h:
    hgt, inc = h["height"][()], h["incidenceAngle"][()]
try:
    import rasterio
    with rasterio.open(K / "deliverables/los_velocity_uncertainty_1sigma_EMPIRICAL_mm_per_yr.tif") as r:
        stated = r.read(1).astype(np.float32)
    assert stated.shape == vel.shape
    stated_src = "deliverables/los_velocity_uncertainty_1sigma_EMPIRICAL_mm_per_yr.tif"
except Exception as exc:                                      # noqa: BLE001
    stated, stated_src = np.full(vel.shape, np.nan, np.float32), f"not read: {exc}"

lat_ax = y0 + dy * np.arange(ny)
lon_ax = x0 + dx * np.arange(nx)
V = json.loads((VD / "validation.json").read_text())
st = V["parameters"]["stations"]
names = list(st)
pieces = V["detail"]["los"]["components"]
ep = {}
with open(VD / "validation_epochs.csv") as fh:
    for r in csv.DictReader(fh):
        ep.setdefault(r["station"], {})[r["date"]] = r

with h5py.File(G / "geo_timeseries_HRRR_demErr.h5", "r") as h:
    dates = [d.decode() for d in h["date"][()]]
T = len(dates)

valid = np.isfinite(vel) & (vel != 0) & np.isfinite(tcoh)
near = np.zeros(vel.shape, bool)
disc200 = {}
for s in names:
    la, lo = float(st[s]["lat"]), float(st[s]["lon"])
    pad = int(2100 / (abs(dy) * k)), int(2100 / (abs(dx) * k * np.cos(np.radians(la))))
    iy, ix = int(round((la - y0) / dy)), int(round((lo - x0) / dx))
    ys, xs = slice(max(0, iy - pad[0]), iy + pad[0] + 1), slice(max(0, ix - pad[1]), ix + pad[1] + 1)
    d = np.hypot((lat_ax[ys][:, None] - la) * k, (lon_ax[xs][None, :] - lo) * k * np.cos(np.radians(la)))
    near[ys, xs] |= (d <= 2000) & valid[ys, xs]
    m = np.zeros(vel.shape, bool)
    m[ys, xs] = (d <= 200) & valid[ys, xs]
    disc200[s] = np.flatnonzero(m)

thinned = False
n_near = int(near.sum())
est_mb = (n_near + a.n_random) * (T * 2 * 0.55 + 40) / 1e6        # int16 series ~55% after compression
if est_mb > a.max_mb:
    thin = np.zeros(vel.shape, bool)
    thin[::2, ::2] = True
    near &= thin
    thinned = True
iy, ix = np.nonzero(near)
rest_y, rest_x = np.nonzero(valid & ~near)
pick = rng.choice(rest_y.size, size=min(a.n_random, rest_y.size), replace=False)
iy = np.r_[iy, rest_y[pick]]
ix = np.r_[ix, rest_x[pick]]
keep = np.r_[np.ones(int(near.sum()), bool), np.zeros(pick.size, bool)]
flat = iy.astype(np.int64) * nx + ix

series = np.full((iy.size, T), -32767, np.int16)
s200 = np.full((len(names), T), np.nan, np.float32)
with h5py.File(G / "geo_timeseries_HRRR_demErr.h5", "r") as h:
    ds = h["timeseries"]
    for t in range(T):
        sl = ds[t] * 1000.0                                      # m -> mm
        v = sl.ravel()[flat]
        ok = np.isfinite(v)
        series[ok, t] = np.clip(np.round(v[ok] * 10), -32766, 32767).astype(np.int16)
        for i, s in enumerate(names):
            w = sl.ravel()[disc200[s]]
            w = w[np.isfinite(w)]
            if w.size:
                s200[i, t] = float(w.mean())


def col(s, c):
    e = ep.get(s, {})
    return [float(e[d][c]) if d in e and e[d][c] not in ("", "nan") else np.nan for d in dates]


f32 = lambda z: np.asarray(z, np.float32)   # noqa: E731
mini = np.arange(T) // 10                   # miaplpy_ministack_size 10
ref = [float(at["REF_LAT"]), float(at["REF_LON"])]
np.savez_compressed(
    OUT / "br4_a1_points.npz",
    row=iy.astype(np.int16), col=ix.astype(np.int16), lat=f32(lat_ax[iy]), lon=f32(lon_ax[ix]),
    rate_mm_yr=f32(vel[iy, ix]), stated_sigma_mm_yr=f32(stated[iy, ix]), temporal_coherence=f32(tcoh[iy, ix]),
    bridged_region=breg[iy, ix].astype(np.int16), bridged=bridged[iy, ix],
    dem_height_m=f32(hgt[iy, ix]), incidence_deg=f32(inc[iy, ix]),
    within_2km_of_station=keep, series_0p1mm=series,
    dates=np.array(dates), ministack=mini.astype(np.int8),
    stations=np.array(names), station_piece=np.array([pieces.get(s, "") for s in names]),
    station_lat=f32([st[s]["lat"] for s in names]), station_lon=f32([st[s]["lon"] for s in names]),
    station_points_200m=np.array([disc200[s].size for s in names]),
    station_radar_mean_200m_mm=s200, station_harness_radar_mm=f32([col(s, "insar_los_mm") for s in names]),
    station_gnss_los_mm=f32([col(s, "gnss_los_mm") for s in names]),
    reference_lat_lon=f32(ref),
)
meta = {"run": "BR4-A1", "grid": "geo (EPSG:4326)", "grid_shape": [ny, nx], "points": int(iy.size),
        "within_2km": int(keep.sum()), "within_2km_before_thinning": n_near, "thinned_2km_every_2nd_row_col": thinned,
        "random_others": int(pick.size), "valid_cells": int(valid.sum()), "dates": T, "first": dates[0],
        "last": dates[-1], "stated_sigma_source": stated_src, "reference_lat_lon": ref,
        "station_series_source": "validation/protocol_BR4_BR4-A/validation_epochs.csv (harness): insar_los_mm, gnss_los_mm",
        "station_points_200m": {s: int(disc200[s].size) for s in names}}
(OUT / "br4_a1_points_meta.json").write_text(json.dumps(meta, indent=1))
print(json.dumps(meta)[:800])
print("npz MB", round((OUT / "br4_a1_points.npz").stat().st_size / 1e6, 1))

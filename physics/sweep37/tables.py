"""Protocol 37 part A: one residual table per model, all from spent (DEV) data. Each builder returns

    dict(key, model, title, what (one line: what y is), unit, y, X {name: column}, group, group_name,
         coords (n,2) or None, time or None, pred or None, source, n_groups_note)

Paths: FLOODSIM, FIRESIM, WINDSIM checkouts and HEAT (staged rescore folder), HEATF (forcing) via environment
variables; defaults are the cloud layout used on 10 Dec 2026. FloodSim files are read from git refs because the
flood fast-loop branches were still open. Nothing here reads a TEST or SEALED reading (see PROTOCOL-37).
"""
from __future__ import annotations

import glob
import io
import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT))
PHYS = ROOT / "results/physics"
FLOODSIM = Path(os.environ.get("FLOODSIM", "/home/user/FloodSim"))
FIRESIM = Path(os.environ.get("FIRESIM", "/home/user/firesim"))
WINDSIM = Path(os.environ.get("WINDSIM", "/home/user/WindSim"))
HEAT = Path(os.environ.get("HEAT", "/mnt/user-data/uploads/heatsim_rescore"))
HEATF = Path(os.environ.get("HEATF", "/mnt/user-data/uploads/heatsim/forcing"))


def _git(ref, path):
    r = subprocess.run(["git", "-C", str(FLOODSIM), "show", f"{ref}:{path}"], capture_output=True, text=True)
    if r.returncode: raise FileNotFoundError(f"{ref}:{path}")
    return r.stdout


def _t(key, model, title, what, unit, y, X, group=None, group_name="", coords=None, time=None, pred=None, source="", gaps=()):
    y = np.asarray(y, float); X = {k: np.asarray(v, float) for k, v in X.items()}
    ok = np.isfinite(y)
    for v in X.values(): ok &= np.isfinite(v)
    f = lambda a: None if a is None else np.asarray(a)[ok]
    X = {k: v[ok] for k, v in X.items()}; X = {k: v for k, v in X.items() if v.std() > 0}
    return dict(key=key, model=model, title=title, what=what, unit=unit, y=y[ok], X=X, group=f(group), group_name=group_name,
                coords=f(coords), time=f(time), pred=f(pred), source=source, gaps=list(gaps), dropped_rows=int((~ok).sum()))


# ------------------------------------------------------------------------------------------------- flood
def flood_river():
    S = json.loads(_git("origin/pr-luostt", "benchmarks/cycles/c2/triage/c2-sites.json")); R = []
    for s in S:
        for m in s["meas"]:
            R.append(dict(site=f'{s["state"][:12]} {s["id"][-4:]}', e=m["e"], flow_vs_q2=m["q"] / s["q2"], bed_deficit=s["deficit"], hidden_bed=s["hidden"],
                          slope=s["slope"], drainage_km2=s["areaKm2"], bridge=s["bridge"], width_m=s["Wm"] or s["W3bf"], bankfull_depth=s["D3bf"],
                          flight_day_depth=s["D3_10"], gauge_cell_x=s["xg"], elevation_m=s["alt"], lat=s["lat"], lon=s["lon"], stage=m["model"]))
    d = pd.DataFrame(R)
    return _t("flood_river", "Flood", "River gauges (cycle 2, no carve)", "model water level minus measured, at 23 DEV gauges, several flows each",
              "m", d.e, {k: d[k] for k in d.columns if k not in ("site", "e", "stage", "lat", "lon")}, d.site, "gauge", d[["lon", "lat"]].values,
              source="FloodSim benchmarks/cycles/c2/triage/c2-sites.json (RT-3 config A)")


def flood_river_g3():
    S = {s["id"]: s for s in json.loads(_git("origin/pr-luostt", "benchmarks/cycles/c2/triage/c2-sites.json"))}
    F = json.loads(_git("origin/pr-luostt", "benchmarks/cycles/c2/fast/results/20261209_230946/fast.json"))["sites"]; R = []
    for f in F:
        s = S.get(f["id"])
        if s is None or f.get("G3") is None: continue
        R.append(dict(e=f["G3"], bed_deficit=s["deficit"], slope=s["slope"], drainage_km2=s["areaKm2"], bridge=float(f["bridge"]),
                      width_m=s["Wm"] or s["W3bf"], bankfull_depth=s["D3bf"], flight_day_depth=s["D3_10"], elevation_m=s["alt"],
                      lat=s["lat"], lon=s["lon"]))
    d = pd.DataFrame(R)
    return _t("flood_river_g3", "Flood", "River gauges after the kept fix (G3)", "model minus measured at the 10 fast-loop gauges with channel roughness fix G3",
              "m", d.e, {k: d[k] for k in d.columns if k not in ("e", "lat", "lon")}, coords=d[["lon", "lat"]].values,
              source="FloodSim c2/fast/results/20261209_230946/fast.json", gaps=["only 10 gauges: anything under |rho| 0.63 cannot reach p 0.05"])


def flood_surge():
    B = json.loads(_git("origin/pr-lhj3wq", "benchmarks/surge/data/baseline.json"))["marks"]
    d = pd.DataFrame([m for m in B if m.get("err") is not None and m["gauge_km"] <= 60])
    qual = d.quality.str.extract(r"([\d.]+)\s*ft")[0].astype(float).fillna(0.4)
    X = dict(gauge_distance_km=d.gauge_km, mark_uncertainty_ft=qual, indoors=d.indoors.astype(float), lat=d.lat, lon=d.lon)
    for w in ("open ocean", "bay or harbor", "sound", "tidal river or creek"): X["water: " + w] = (d.water == w).astype(float)
    for t in ("Mud", "Debris", "Seed line"): X["mark type: " + t.lower()] = (d.type == t).astype(float)
    return _t("flood_surge", "Flood", "Storm surge: Sandy high-water marks", "nearest tide-gauge peak minus the surveyed mark (the baseline FloodSim must beat; no model run yet)",
              "m", d.err, X, d.gauge2, "tide gauge", d[["lon", "lat"]].values, pred=d.wse + d.err, source="FloodSim benchmarks/surge/data/baseline.json (836 marks within 60 km)",
              gaps=["FloodSim itself has not been run on Sandy (waits on Kyle's go): these are the gauge baseline's misses"])


def flood_tidal():
    d = pd.read_csv(io.StringIO(_git("origin/pr-fu9288", "benchmarks/tidal/triage/onset.csv")))
    X = dict(onset_level_m=d.z0, depth_per_m_of_tide=d.slope, floods_per_year=d.per_yr, wet_tides=d.n_wet, tides_seen=d.n_hw, onset_skill=d.csi,
             lat=d.lat, lon=d.lon)
    for g in sorted(d.gauge.unique()): X[f"gauge: {g}"] = (d.gauge == g).astype(float)
    return _t("flood_tidal", "Flood", "Tidal (sunny-day) street sensors", "still-water rule depth minus sensor depth, mean per sensor (triage, no FloodSim run)",
              "in", d.bias_s1_in, X, coords=d[["lon", "lat"]].values, source="FloodSim benchmarks/tidal/triage/onset.csv",
              gaps=["one number per sensor; the per-tide rows live on THE-COW and were not re-read", "onset level and onset skill were fitted on the same tides, so their link to the error is partly built in"])


def flood_sealevel():
    src = (ROOT / "physics/sealevel/p36_compressor.py").read_text().split("def run(")[0].replace("from physlib.sealevel_terms import FLOOD_SEALEVEL", "")
    ns = {"__file__": str(ROOT / "physics/sealevel/p36_compressor.py"), "sys": type("S", (), {"argv": ["x"], "path": sys.path})}
    exec(compile(src.replace("import json, sys", "import json"), "p36", "exec"), ns); R, _ = ns["rows"]()
    d = pd.DataFrame(R)
    return _t("flood_sealevel", "Flood", "Sea-level rise: tide-gauge hindcast", "measured high-tide range change minus the model's (it assumes none), per gauge and year",
              "m", d.y_, dict(sea_level_rise_m=d.dmsl, sea_level_wobble_m=d.msl_var, seasonal_swing=d.seas, tide_range_m=d["gt"], estuary=d.estuary, year=d.year),
              d.station, "tide gauge", time=d.year, source="gridzip-lab results/physics/sealevel_dev_score.json (10 DEV gauges)")


def flood_walls():
    out = []
    for f in ("flood_walls_a13",):
        w = json.loads((PHYS / f"{f}.json").read_text())["all"]; out.append(pd.DataFrame(dict(y=w["_y"], mu=w["_mu"], id=w["_ids"])))
    d = pd.concat(out); town = None
    return _t("flood_walls", "Flood", "Street flooding at house walls (two towns)", "model depth at the wall minus the surveyed mark", "m", d.y,
              {}, None, "", source="gridzip-lab results/physics/flood_walls_a13.json",
              gaps=["16 marks and no inputs stored with them: only the level and the town split can be read",
                    "street ponding (pluvial) has no model-vs-sensor residuals yet: the FloodNet fast loop has not run"])


# -------------------------------------------------------------------------------------------------- wind
def wind_street():
    from physics import research_wind as RW
    sides = RW.build_sides(); parts = []
    p = np.genfromtxt(PHYS / "f3s6_R0_points.csv", delimiter=",", names=True)
    parts.append(pd.DataFrame(dict(x=p["x"], y=p["y"], obs=p["vs_obs"], pred=p["vs_pred"], case="AIJ C (cube array)")))
    p = np.genfromtxt(PHYS / "t21_1H_points.csv", delimiter=",", names=True)
    parts.append(pd.DataFrame(dict(x=p["x"], y=p["y"], obs=p["speed_obs"], pred=p["speed_pred"], case="T21 array")))
    for dname in "NESW":
        p = np.genfromtxt(PHYS / f"caseE_{dname}_points.csv", delimiter=",", names=True)
        parts.append(pd.DataFrame(dict(x=p["x_east"], y=p["y_north"], obs=p["ratio_obs"], pred=p["ratio_pred"], case=f"AIJ E (city) wind {dname}")))
    d = pd.concat(parts, ignore_index=True)
    for k, v in sides.items(): d[k] = v
    d = d[(d.obs > 0) & (d.pred > 0)].copy(); e = np.log(d.pred / d.obs)
    for c in ("obs", "pred"): d[c] = d[c] / d.groupby("case")[c].transform("median")      # cases use different speed units
    X = dict(side_wall=d.side_wall, lee_wall=d.lee_wall, front_wall=d.front_wall, cells_to_wall=d.wall_cells_r,
             near_wall=(d.wall_cells_r < 4).astype(float))      # measured and modelled speed are parts of the error itself: contrast only
    off = {c: i * 10.0 for i, c in enumerate(d.case.unique())}
    return _t("wind_street", "Wind", "Street wind speed (LBM, wind-tunnel cases)", "log of modelled over measured speed ratio at each probe (0.1 = 10 % fast)",
              "ln ratio", e, X, d.case, "tunnel case", np.column_stack([d.x + d.case.map(off) * 1000, d.y]), pred=np.log(d.pred),
              source="gridzip-lab results/physics f3s6_R0, t21_1H, caseE_* points (runs before the 5 Dec body-force fix)",
              gaps=["all runs predate the body-force fix (WindSim PR 52); step 17 has not run because the GPU is on flood"])


# -------------------------------------------------------------------------------------------------- heat
def heat_air(per_sensor=160, seed=37):
    ns = {"__name__": "p37h", "__file__": str(ROOT / "physics/heatc2/p31_research_terms.py")}
    src = (ROOT / "physics/heatc2/p31_research_terms.py").read_text().split("rows, days = [], []")[0]
    argv = sys.argv; sys.argv = ["x", str(HEAT), str(HEATF), "/tmp/p37_heat"]
    try: exec(compile(src, "p31", "exec"), ns)
    finally: sys.argv = argv
    rng = np.random.default_rng(seed); out = []
    for city, la, lo, yr, M, O, io_, om in ns["frames"]():
        f = ns["forcing"](la, lo, yr); idx = M.index; off = (io_ - om).median(axis=1)
        E = M.add(off, axis=0).sub(O.reindex(idx)); X = E.stack().rename("y").reset_index(); X.columns = ["time", "site", "y"]
        X["pred"] = M.add(off, axis=0).stack().reindex(pd.MultiIndex.from_frame(X[["time", "site"]])).values
        g = lambda k: f[k].reindex(idx).reindex(X.time).values
        X["sun_w_m2"] = g("S"); X["wind_m_s"] = g("U"); X["air_temp_c"] = g("T") - 273.15; X["cloud"] = g("cloud"); X["soil_moisture"] = g("sm")
        X["mixing_depth_m"] = g("hbl"); X["rain"] = g("rain"); X["humidity_q"] = g("q"); X["diffuse_share"] = g("Sdif") / np.maximum(g("S"), 1.0)
        lh = (X.time.dt.hour + X.time.dt.minute / 60 + lo / 15.0) % 24
        X["local_hour_sin"] = np.sin(2 * np.pi * lh / 24); X["local_hour_cos"] = np.cos(2 * np.pi * lh / 24); X["night"] = (X.sun_w_m2 < 1).astype(float)
        X["sun_over_wind"] = X.sun_w_m2 / np.maximum(X.wind_m_s, 0.5); X["city"] = city; X["key"] = city + ":" + X.site.astype(str)
        X["t"] = (X.time - X.time.min()).dt.total_seconds() / 3600.0
        X = X.dropna(); X = X[X.groupby("key").cumcount().pipe(lambda c: X.assign(_r=rng.random(len(X))).groupby("key")._r.rank(method="first") <= per_sensor)]
        out.append(X)
    d = pd.concat(out, ignore_index=True).sort_values(["key", "t"]).reset_index(drop=True)
    feats = ["sun_w_m2", "wind_m_s", "air_temp_c", "cloud", "soil_moisture", "mixing_depth_m", "rain", "humidity_q", "diffuse_share",
             "local_hour_sin", "local_hour_cos", "night", "sun_over_wind"]
    t = _t("heat_air", "Heat", "Street air temperature (13 sensor networks)", "HeatSim 0.7.0 anchored street air minus the sensor, per sensor and hour (sampled)",
           "K", d.y, {k: d[k] for k in feats}, d.key, "sensor", time=d.t, pred=d.pred, source="THE-COW ~/.cache/heatsim_rescore phys_all_passing + obs_centered + hyperlocal (spent)",
           gaps=[f"{per_sensor} random hours per sensor (the full table is millions of rows)", "no sensor siting inputs (shade, height, shield type) exist in the tables"])
    t["city"] = d.city.values; return t


# -------------------------------------------------------------------------------------------------- fire
FIRES = ("camp_2018", "tubbs_2017", "marshall_2021", "east_troublesome_2020")


def _fire_npz(fire):
    f = sorted(glob.glob(str(FIRESIM / f"results/error_tables/{fire}_H3E1_a32.npz")) or glob.glob(str(FIRESIM / f"results/error_tables/{fire}_*.npz")))
    return np.load(f[-1], allow_pickle=True), Path(f[-1]).name


def fire_spread():
    P = []
    for fi in FIRES:
        d, nm = _fire_npz(fi); to, tm = d["t12_t_obs"], d["t12_t_mod"]
        y = np.isfinite(tm).astype(float) - np.isfinite(to).astype(float)        # +1 model burned and the fire did not; -1 model missed
        q = pd.DataFrame(dict(y=y, fire=fi.rsplit("_", 1)[0], wind_10m=d["t12_u10_all"], calm_hours=d["t12_calm_all"], night_hours=d["t12_night_all"],
                              fuel_moisture=d["t12_moist_all"], humidity=d["t12_rh_all"], wind_run=d["t12_run_all"], distance_from_start_m=d["t12_dist"],
                              path_grass=d["t12_line_grass"], path_shrub=d["t12_line_shrub"], path_timber=d["t12_line_timber"], path_nonburnable=d["t12_line_nonburn"],
                              path_developed=d["t12_line_developed"], path_canopy=d["t12_line_canopy"], path_upslope=d["t12_line_slope_run"],
                              road_distance_m=d["t12_road_dist"], elevation_m=d["t12_elev"], buildings_100m=d["t12_bld100"],
                              canopy_base_height=d["t12_cbh"], canopy_density=d["t12_cbd"], row=d["t12_row"], col=d["t12_col"]))
        P.append(q)
    d = pd.concat(P, ignore_index=True); off = d.fire.map({f: i for i, f in enumerate(d.fire.unique())}) * 5000
    return _t("fire_spread", "Fire", "Fire spread: where the fire reached (4 calibration fires)", "+1 the model burned a point the real fire did not, -1 it missed one, 0 agree",
              "reach", d.y, {k: d[k] for k in d.columns if k not in ("y", "fire", "row", "col")}, d.fire, "fire", np.column_stack([d.col + off, d.row]),
              source="FireSim results/error_tables/*_H3E1_a32.npz", gaps=["tables are from run A32 (M3-era), not the current M5 + S1 model: the fast loop has not written new tables",
              "only 4 fires: a between-fire signal needs 6 groups, so fire-level causes cannot be tested",
              "points sit 300 m apart and neighbours share errors, so the p values here are optimistic"])


def fire_houses():
    P = []
    for fi in FIRES:
        d, nm = _fire_npz(fi)
        q = pd.DataFrame(dict(y=d["t3_mod"] - d["t3_obs"], pred=d["t3_mod"], fire=fi.rsplit("_", 1)[0], houses_in_block=d["t3_n"], wind_10m=d["t3_u10_all"],
                              night_hours=d["t3_night_all"], fuel_moisture=d["t3_moist_all"], humidity=d["t3_rh_all"], distance_from_start_m=d["t3_dist"],
                              path_grass=d["t3_line_grass"], path_timber=d["t3_line_timber"], path_developed=d["t3_line_developed"], path_canopy=d["t3_line_canopy"],
                              road_distance_m=d["t3_road_dist"], elevation_m=d["t3_elev"], buildings_100m=d["t3_bld100"], gap_under_10m=d["t3_gap"][:, 3],
                              embers_300m=d["t3_ember"][:, 1], embers_3km=d["t3_ember"][:, 3], block=d["t3_block3km"]))
        P.append(q)
    d = pd.concat(P, ignore_index=True)
    return _t("fire_houses", "Fire", "Houses lost per block (4 calibration fires)", "modelled share of houses lost minus the real share, per block the fire reached",
              "share", d.y, {k: d[k] for k in d.columns if k not in ("y", "fire", "block", "pred")}, d.fire + ":" + d.block.astype(str), "3 km block", pred=d.pred,
              source="FireSim results/error_tables/*_H3E1_a32.npz (t3)", gaps=["A32 tables (before the S1 house rule); Almeda, the fast-loop target, has no table"])


# ------------------------------------------------------------------------------------------------ ground
def ground():
    g = json.loads((PHYS / "ground_triage26.json").read_text()); d = pd.DataFrame([s for s in g["stations"] if s.get("usable")])
    X = {k: d[k] for k in ("gnss_noise", "radar_noise", "ring_sd", "ring_signed", "low_coh", "resid_annual", "ref_km", "mount", "saw", "n200", "stat_gap", "gnss_gap")}
    return _t("ground", "Ground", "Ground movement vs GPS stations (5 spent sites)", "InSAR rate minus the GPS rate at each station, after taking off each site's middle offset (its reference)",
              "mm/yr", d.r_raw - d.groupby("site").r_raw.transform("median"), X, d.site, "site", d[["lon", "lat"]].values, source="gridzip-lab results/physics/ground_triage26.json",
              gaps=["34 stations over 5 sites; Seattle's 28 pairs are not in gridzip-lab (kept on THE-COW)"])


# --------------------------------------------------------------------------------------------- hurricane
def _hur(which, title, what):
    d = pd.read_pickle(WINDSIM / "hurricane/out/c1_rows.pkl"); d = d[~d.lost & d.axis_ok].copy()
    feats = dict(lead_h=d.lead, start_wind_kt=d.vmax, start_lat=d.lat, start_lon=d.lon, storm_speed=d.speed, storm_size_r34=d.r34,
                 model_turn_deg=d.mturn, spin=d.spin, jet_wind_200=d.u200, shear=d.shr, last_run_error=d["lag_" + ("ex" if which == "along" else "ey")],
                 start_motion=d["imot_" + which], northwest_drift=d["nw_" + which])
    return _t(f"hurricane_{which}", "Hurricane", title, what, "km", d[which], feats, d.id, "storm", time=(d.t0 - d.t0.min()).dt.total_seconds() / 3600.0, pred=d["fdisp_along"] if which == "along" else None,
              source="WindSim hurricane/out (r8 fixes, Atlantic 2018-2021, HURDAT2 2025 release)",
              gaps=["track only: intensity residuals need the intensity model rerun and were not rebuilt", "2026 season (TEST) and East Pacific (SEALED) untouched"])


def hurricane_along(): return _hur("along", "Hurricane track: too fast or too slow", "forecast minus real position along the real path (+ = model ahead), 24/48/72 h")
def hurricane_cross(): return _hur("cross", "Hurricane track: left or right of path", "forecast minus real position across the real path (+ = right of path), 24/48/72 h")


BUILDERS = [flood_river, flood_river_g3, flood_surge, flood_tidal, flood_sealevel, flood_walls, wind_street, heat_air, fire_spread, fire_houses,
            ground, hurricane_along, hurricane_cross]

if __name__ == "__main__":
    for b in BUILDERS:
        if len(sys.argv) > 1 and b.__name__ not in sys.argv[1:]: continue
        try:
            t = b(); G = len(set(map(str, t["group"]))) if t["group"] is not None else 0
            print(f'{t["key"]:18s} n={len(t["y"]):6d} inputs={len(t["X"]):2d} groups={G:4d} sd={t["y"].std():.3g} mean={t["y"].mean():+.3g} dropped={t["dropped_rows"]}')
        except Exception as e:
            print(b.__name__, "FAILED", type(e).__name__, str(e)[:300])

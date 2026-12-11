"""PROTOCOL-38C A16 (11 Dec 2026): the input Monte Carlo (`physlib.inputmc.input_budget`) on every model's current error table.

The engines cannot be rerun thousands of times on CPU, so each model gets a first-order stand-in: the engine's own
prediction at each site plus (input change) x (a sensitivity measured in a paired engine run, or a stated relation).
Spreads and their sources are in A16. `obs_sd` is the measurement's own error: a second number, never the verdict.
PYTHONPATH=.:physics python physics/sweep38/input_budget.py -> results/physics/sweep38/input_budget.json
"""
import io, json, pathlib, subprocess, sys
import numpy as np, pandas as pd
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
from physlib.inputmc import input_budget
from sweep37 import tables as T
ROOT = pathlib.Path(__file__).resolve().parents[2]; OUT = ROOT / "results/physics/sweep38/input_budget.json"; N = 2000
git = lambda repo, ref, p: subprocess.run(["git", "-C", repo, "show", f"{ref}:{p}"], capture_output=True, text=True, check=True).stdout


def shared_by(group, sd):
    """One draw per group (a datum per tide gauge, an anchor per city), shared by that group's sites."""
    u, idx = np.unique(np.asarray(group), return_inverse=True)
    return lambda rng, base: base + rng.normal(0.0, sd, len(u))[idx]


def run(name, model, inputs, spreads, obs, unit, obs_sd, assumed=(), note="", n_label="sites"):
    r = input_budget(model, inputs, spreads, obs, n=N, seed=38); msr = r["rmse"] ** 2
    osd = np.broadcast_to(np.asarray(obs_sd, float), np.shape(obs)); r["obs_share"] = float(min(1.0, np.mean(osd ** 2) / msr)); r["share_with_obs"] = float(min(1.0, (r["input_sd"] ** 2 + np.mean(osd ** 2)) / msr))
    r["inside_2sd_with_obs"] = float(np.mean(np.abs(np.asarray(r["residual"])) <= 2 * np.sqrt(np.asarray(r["site_sd"]) ** 2 + osd ** 2)))
    r.update(model=name, unit=unit, assumed=list(assumed), note=note, n_label=n_label); r.pop("site_sd"); r.pop("residual")
    print(f"{name:34s} n {r['n_sites']:5d}  rmse {r['rmse']:.3f} {unit:6s} input sd {r['input_sd']:.3f}  share {r['share']:.2f}  (+meas {r['share_with_obs']:.2f})  in2sd {r['inside_2sd']:.2f}  {r['verdict']}  " +
          " ".join(f"{k} {v:.2f}" for k, v in r["by_input"].items()))
    return r


def ponding():
    d = pd.read_csv(io.StringIO(git(str(ROOT), "origin/claude/project-thread-0nuguk", "physics/pluvial_round2/probe3-rows.csv")))
    full = d.rs_grate_full.values.astype(float)
    # rain: depth ~ rain^0.87 (their paired rain runs); ground at the sensor cell: 5 cm on a 2 m cell mean = 2 in, 1:1 on depth;
    # catch basin positions: measured at Linden only (real positions cut depth 6.3 of 11.5 in where grates run full): a one-sided draw there
    m = lambda v: np.clip(v["depth"] * np.clip(v["rain"], 0.05, None) ** 0.87 * (1 - v["basin"]) - v["ground"], 0, None)
    return run("Street ponding (7 sensors)", m, dict(depth=d.rs_in.values, rain=np.ones(len(d)), ground=np.zeros(len(d)), basin=np.zeros(len(d))),
               dict(rain=("rel", 0.22), ground=2.0, basin=lambda rng, base: full * rng.uniform(0, 0.55, len(base))), d.sensor_in.values, "in", 0.5,
               assumed=["catch basin effect measured at one sensor only"], note="RS setup, storm of 2 Aug")


def river():
    S = json.loads(T._git("origin/pr-luostt", "benchmarks/cycles/c2/triage/c2-sites.json")); rows = []
    for s in S:
        m = pd.DataFrame(s["meas"]); k = np.polyfit(np.log(m.q), m.model, 1)[0] if len(m) >= 3 and m.q.max() / m.q.min() > 1.2 else np.nan
        rows.append(dict(model=m.model.median(), obs=m.obs.median(), k=k, depth=max(0.2, m.model.median() - s["bedLow"]), d10=s.get("D3_10") or np.nan))
    d = pd.DataFrame(rows); d["k"] = d.k.fillna(d.k.median()).clip(0.05, None); d["d10"] = d.d10.fillna(d.d10.median())
    # flow 5 % x the site's own stage response to flow; roughness 25 % x 0.6 x depth (Manning, wide channel);
    # bed under the lidar-day water: half the flight-day depth as spread x 0.3 m of stage per m of bed (measured in G36 at MN and NH); datum 7 cm
    m = lambda v: d.model.values + d.k.values * v["lnq"] + 0.6 * d.depth.values * v["lnn"] - 0.3 * v["bed"] + v["datum"]
    z = np.zeros(len(d))
    return run("River gauges (23)", m, dict(lnq=z, lnn=z, bed=z, datum=z), dict(lnq=0.05, lnn=0.25, bed=lambda rng, base: base + rng.normal(0, 1, len(base)) * 0.5 * d.d10.values, datum=0.07), d.obs.values, "m", 0.03,
               assumed=["roughness 25 %", "bed spread = half the flight-day depth"], note="cycle 2 table, no carve; one row per gauge (middle flow)")


def tidal():
    t = T.flood_tidal(); X = t["X"]; y = np.asarray(t["y"], float); slope = np.asarray(X["depth_per_m_of_tide"], float); g = np.argmax(np.c_[X["gauge: battery"], X["gauge: kingspt"], X["gauge: sandyhook"]], 1)
    # onset level taken from the map instead of fitted: datum transfer 9.1 cm shared per tide gauge + lidar ground 10 cm, x the sensor's depth per m of tide
    m = lambda v: y - 39.37 * slope * (v["datum"] + v["ground"])
    return run("Tidal street sensors (23)", m, dict(datum=np.zeros(len(y)), ground=np.zeros(len(y))), dict(datum=shared_by(g, 0.091), ground=0.10), np.zeros(len(y)), "in", 0.5,
               note="still-water rule; residual is with onset fitted per sensor, input spread is what the map's onset would add")


def surge():
    t = T.flood_surge(); y = np.asarray(t["y"], float); m = lambda v: y + v["datum"] + v["peak"]
    return run("Storm surge marks (855, baseline)", m, dict(datum=np.zeros(len(y)), peak=np.zeros(len(y))), dict(datum=shared_by(t["group"], 0.091), peak=0.03), np.zeros(len(y)), "m", np.asarray(t["X"]["mark_uncertainty_ft"], float) * 0.3048,
               assumed=["gauge peak reading 3 cm"], note="nearest tide-gauge peak, no FloodSim run", n_label="marks")


def walls():
    out = []
    for f in sorted((ROOT / "results/physics").glob("*.json")):
        try: w = json.loads(f.read_text()).get("all", {})
        except Exception: continue
        if isinstance(w, dict) and "_mu" in w and "_y" in w: out.append(pd.DataFrame(dict(y=w["_y"], mu=w["_mu"])))
    d = pd.concat(out).drop_duplicates(); t = T.flood_walls();
    if len(d) != len(t["y"]): d = pd.DataFrame(dict(y=np.asarray(t["y"], float), mu=np.full(len(t["y"]), np.nan)))
    mu = np.where(np.isfinite(d.mu.values), d.mu.values, 1.0); y = d.y.values
    # rain 22 % on the modelled depth (linear), lidar ground 10 cm at the wall
    m = lambda v: mu * v["rain"] + v["ground"]
    return run("Street flooding at house walls (16)", m, dict(rain=np.ones(len(y)), ground=np.zeros(len(y))), dict(rain=("rel", 0.22), ground=0.10), mu - y, "m", 0.06, assumed=["mark survey 6 cm"], n_label="marks")


def wind():
    B = "origin/claude/project-thread-fnbdyl"; rd = lambda ref, p: pd.read_csv(io.StringIO(git("/home/user/WindSim", ref, f"docs/validation/{p}/points_1H_HP.csv"))).round({"x": 3, "y": 3}).groupby(["x", "y"], as_index=False).mean(numeric_only=True)
    a = rd(B, "wind_c2/t12"); b = rd("origin/main", "f3_step15/RB_A16"); a = a.merge(b[["x", "y", "speed_pred"]].rename(columns=dict(speed_pred="rb")), on=["x", "y"], how="left"); lp = np.log(a.speed_pred.values)
    gx = np.zeros(len(a)); gy = np.zeros(len(a))
    for i, r in a.iterrows():                                                    # steepest neighbor slope of ln model speed, per m of tunnel
        for col, other, gout in (("x", "y", gx), ("y", "x", gy)):
            nb = a[(a[other] == r[other]) & (a[col] != r[col])]
            if len(nb): j = (nb[col] - r[col]).abs().idxmin(); gout[i] = (lp[j] - lp[i]) / (a[col][j] - r[col])
    dinfl = np.nan_to_num(np.log(a.speed_pred / a.rb).values)                    # what the inflow + force change did at each point (a ~30 % turbulence change)
    # probe position 2 mm each way; inflow turbulence 10 % = a third of the measured T12 change, one shared draw; averaging: split-half p95 0.122 -> sd 0.044
    m = lambda v: lp + gx * v["px"] + gy * v["py"] + dinfl * v["inflow"] + v["avg"]
    z = np.zeros(len(a))
    return run("Street wind, tunnel case (105 points)", m, dict(px=z, py=z, inflow=z, avg=z), dict(px=0.002, py=0.002, inflow=("shared", 1 / 3), avg=0.044), np.log(a.speed_obs.values), "ln", 0.05,
               assumed=["probe position 2 mm", "inflow turbulence 10 %", "tunnel reading 5 %"], note="T12 run (16 cells per building height, refined)", n_label="points")


def fire():
    # Almeda, the one fire with a current over-spread table: model 298 km2 at 17.25 h vs 23 km2 mapped. Spread rate ~ wind^1.2 (Rothermel-type), area ~ rate^2;
    # fuel moisture: 10 % of rate per point (assumed); start point moves the footprint, not its size (0.1 ln allowed)
    m = lambda v: np.log(298.0) + 2 * 1.2 * np.log(np.clip(v["wind"], 0.2, None)) - 2 * 0.10 * v["moist"] + v["start"]
    return run("Fire spread, Almeda (1 fire)", m, dict(wind=np.ones(1), moist=np.zeros(1), start=np.zeros(1)), dict(wind=("rel", 0.20), moist=2.0, start=0.1), np.log([23.0]), "ln area", 0.2,
               assumed=["fuel moisture 2 points, 10 % of spread rate per point", "start point effect on area", "mapped area 20 %"], note="burned area at hour 17; one fire only", n_label="fire")


def heat():
    d = pd.read_parquet("/mnt/project-files/heat-error-research/tables/p43_c3f_sensorhour.parquet", columns=["site", "city", "e"]).dropna(); s = d.sample(20000, random_state=38)
    off = d.groupby(["city", "site"]).e.mean(); off = off - off.groupby("city").transform("mean")                    # per-sensor fixed offsets about the city mean (P40: mounting and calibration)
    e = s.e.values; m = lambda v: e + v["anchor"] + v["station_noise"]
    r = run("Heat, street sensors (7 cities)", m, dict(anchor=np.zeros(len(e)), station_noise=np.zeros(len(e))), dict(anchor=shared_by(s.city.values, 0.17), station_noise=0.2), np.zeros(len(e)), "K", float(off.std()),
            assumed=["station reading 0.2 K"], note="candidate c3f, sensor-hours (20,000 sampled); measurement error = per-sensor fixed offsets", n_label="sensor-hours")
    return r


def hurricane():
    a = T.hurricane_along(); c = T.hurricane_cross(); out = []
    for lead in (24, 48, 72):
        k = np.asarray(a["X"]["lead_h"]) == lead; w = np.asarray(a["X"]["start_wind_kt"], float)[k]; ya = np.asarray(a["y"], float)[k]; yc = np.asarray(c["y"], float)[np.asarray(c["X"]["lead_h"]) == lead][: len(ya)]
        pos = np.where(w >= 96, (12.3 + 11.2) / 2, np.where(w >= 64, (23.2 + 14.9) / 2, (34.5 + 22.0) / 2)) * 1.852 / np.sqrt(2)      # km per axis, Landsea and Franklin 2013
        keep = 0.7 * np.exp(-lead / 48.0)                                                                                        # how much of a start offset is still there (cycle 1, F2)
        y2 = np.r_[ya, yc[: len(ya)]]; p2 = np.r_[pos, pos[: len(yc[: len(ya)])]]
        m = lambda v, y2=y2, keep=keep: y2 + keep * v["start"]
        out.append(run(f"Hurricane track, {lead} h", m, dict(start=np.zeros(len(y2))), dict(start=lambda rng, base, p2=p2: base + rng.normal(0, 1, len(base)) * p2), np.zeros(len(y2)), "km", p2,
                       note="start position from published best-track uncertainty; the verifying position has the same uncertainty (measurement)", n_label="forecast axes"))
    return out


def ground():
    # CORRECTED 11 Dec (ground thread, gridzip-lab PR 60): radar_noise / gnss_noise in ground_triage26 are per-date scatter in mm, not rate
    # sigmas. Rate sigmas (AR(1)) per station come from results/physics/ground_noise_units.json on that branch.
    G = json.loads(git(str(ROOT), "origin/claude/project-thread-oke8v8", "results/physics/ground_noise_units.json"))["five_sites_as_PR59"]["rows"]
    y = np.array([r["miss"] for r in G], float); rn = np.array([r["radar_ar1"] for r in G], float); gn = np.array([r["gnss_ar1"] for r in G], float)
    m = lambda v: y + v["radar"]
    return run("Ground movement vs GPS (34 stations)", m, dict(radar=np.zeros(len(y))), dict(radar=lambda rng, base: base + rng.normal(0, 1, len(base)) * rn), np.zeros(len(y)), "mm/yr", gn,
               note="input = each point's radar rate noise (AR(1), from its own series); measurement = each GPS station's rate noise. First version wrongly used per-date scatter in mm as a rate", n_label="stations")


if __name__ == "__main__":
    R = []
    for f in (ponding, river, tidal, surge, walls, wind, fire, heat, hurricane, ground):
        r = f(); R += r if isinstance(r, list) else [r]
    OUT.write_text(json.dumps(dict(protocol="38C A16", draws=N, cover=0.5, not_run={"Sea-level rise": "the model assumes no change; no input to vary", "Compound flooding": "no real storm run yet"}, results=R), indent=1))
    print("wrote", OUT)

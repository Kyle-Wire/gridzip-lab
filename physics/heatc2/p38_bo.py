"""Protocol 38 part C: BO over HeatSim knobs on the 7-city DEV set, one HeatSim run set per BO step, resumable.
    python physics/heatc2/p38_bo.py <work> <heatsim checkout> <obs dir> <obs_centered dir> <spec.json> [budget]
spec.json: {"knobs": [["HEATSIM_SOIL_FC", 0.22, 0.45, false], ...], "start": [[0.30, ...]]}
Each step: run validation/hybrid/run_city.py for every DEV city with the knobs in the environment (4 at a time), score
pooled hourly RMSE of street air with station level (hourly median of ISD minus open-site node, as Protocol 27/31),
centred obs, then append to <work>/tried.json. Scores per window and per city go to <work>/runs/<i>/score.json.
"""
import json, os, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np, pandas as pd, xarray as xr

W, HS, OBS, OBC, SPEC = map(Path, sys.argv[1:6]); BUDGET = int(sys.argv[6]) if len(sys.argv) > 6 else 8
CITIES = [("Bern", 2019), ("Biel", 2023), ("Amsterdam", 2018), ("Ghent", 2019), ("Rennes", 2018), ("Zurich", 2020), ("Basel", 2022)]
LON = {}
spec = json.loads(SPEC.read_text()); W.mkdir(parents=True, exist_ok=True)
TR = W / "tried.json"
state = json.loads(TR.read_text()) if TR.exists() else {"bounds": [[k[1], k[2]] for k in spec["knobs"]], "log": [k[3] for k in spec["knobs"]], "tried": []}


def run_set(x, d):
    d.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ, PYTHONWARNINGS="ignore", HEATSIM_CACHE=os.environ.get("HEATSIM_CACHE", "/home/user/hcache"))
    for (k, *_), v in zip(spec["knobs"], x): env[k] = repr(float(v))

    def one(cy):
        c, y = cy
        if (d / f"{c}_{y}.nc").exists(): return c, 0, 0.0
        t = time.time()
        r = subprocess.run([sys.executable, str(HS / "validation/hybrid/run_city.py"), str(OBS), c, str(y), str(d)], env=env,
                           capture_output=True, text=True)
        (d / f"{c}.log").write_text(r.stdout + r.stderr); return c, r.returncode, (time.time() - t) / 60
    with ThreadPoolExecutor(4) as ex:
        for c, rc, m in ex.map(one, sorted(CITIES, key=lambda cy: -os.path.getsize(OBS / f"{cy[0]}.parquet"))):
            print(f"  {c} rc={rc} {m:.1f} min", flush=True)
            if rc: raise RuntimeError(f"{c} failed, see {d}/{c}.log")


def score(d):
    rows, per = [], {}
    for c, y in CITIES:
        ds = xr.open_dataset(d / f"{c}_{y}.nc"); lo = float(ds.attrs["lon"])
        m = ds.air_temperature.to_pandas(); mo = ds.open_site_temperature_unanchored.to_pandas()
        isd = pd.read_parquet(d / f"{c}_{y}_isd.parquet")
        io = isd.pivot_table(index="time", columns="sid", values="T").reindex(m.index)
        io = io[[s for s in io.columns if "ISD_" + s in mo.columns]]
        off = (io - mo[["ISD_" + s for s in io.columns]].set_axis(io.columns, axis=1)).median(axis=1)
        oc = pd.read_csv(OBC / f"{c}.csv", parse_dates=["time"], dtype={"site": str})
        O = oc[oc.time.isin(m.index)].pivot_table(index="time", columns="site", values="T")
        cols = [s for s in O.columns if s in m.columns]
        E = m[cols].add(off, axis=0).sub(O[cols].reindex(m.index))
        e = E.stack().rename("e").reset_index(); e.columns = ["time", "site", "e"]; e["city"] = c
        e["hl"] = ((e.time.dt.hour + lo / 15.0) % 24).astype(int); rows.append(e)
        per[c] = float(np.sqrt((e.e ** 2).mean()))
    A = pd.concat(rows); A["win"] = pd.cut(A.hl, [-1, 5, 11, 17, 23], labels=["night", "morning", "afternoon", "evening"])
    win = A.groupby("win", observed=True).e.apply(lambda v: float(np.sqrt((v ** 2).mean()))).to_dict()
    A.to_parquet(d / "errors.parquet")
    return dict(rmse=float(np.sqrt((A.e ** 2).mean())), windows=win, cities=per, n=int(len(A)))


from physlib import bo_loop as B
i = len(state["tried"])
while i < BUDGET:
    if i < len(spec.get("start", [])): x = spec["start"][i]
    else:
        to_u, from_u = B._scaler(state["bounds"], state["log"])
        rng = np.random.default_rng(100 + i)
        Xl = [to_u(np.array(t["x"], float)) for t in state["tried"]]; y = np.array([t["score"] for t in state["tried"]], float)
        x = list(from_u(B.suggest(Xl, y, len(state["bounds"]), rng)))
    d = W / "runs" / f"{i:02d}"
    print(f"step {i}: x={np.round(x, 4).tolist()}  {time.strftime('%H:%M:%S')}", flush=True)
    run_set(x, d); s = score(d); (d / "score.json").write_text(json.dumps(dict(x=x, **s), indent=1))
    state["tried"].append({"x": [float(v) for v in x], "score": s["rmse"]}); TR.write_text(json.dumps(state, indent=1))
    print(f"step {i} done: rmse {s['rmse']:.4f} K  windows {({k: round(v, 3) for k, v in s['windows'].items()})}", flush=True)
    i += 1
print("ALL_DONE", flush=True)

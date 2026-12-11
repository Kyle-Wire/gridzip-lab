"""Protocol 41 fast loop: fixed switch sets (strings, not BO floats) on the 7-city DEV set; resumable per city.
    python physics/heatc2/p41_fast.py <work> <heatsim checkout> <obs dir> <obs_centered dir> <label> [ENV=VAL ...]
Scores as Protocol 38 (raw) plus, internal only (Kyle 10 Dec), with each sensor's fixed day/night offset removed
(learned on odd days, scored on even days); both are written to <work>/<label>/score.json."""
import json, os, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np, pandas as pd, xarray as xr
W, HS, OBS, OBC = map(Path, sys.argv[1:5]); LABEL = sys.argv[5]
ENV = dict(a.split("=", 1) for a in sys.argv[6:])
CITIES = [("Bern", 2019), ("Biel", 2023), ("Amsterdam", 2018), ("Ghent", 2019), ("Rennes", 2018), ("Zurich", 2020), ("Basel", 2022)]
d = W / LABEL; d.mkdir(parents=True, exist_ok=True)
env = dict(os.environ, PYTHONWARNINGS="ignore", HEATSIM_CACHE=os.environ.get("HEATSIM_CACHE", "/home/user/hcache"), **ENV)


def one(cy):
    c, y = cy
    if (d / f"{c}_{y}.nc").exists(): return c, 0, 0.0
    t = time.time()
    r = subprocess.run([sys.executable, str(HS / "validation/hybrid/run_city.py"), str(OBS), c, str(y), str(d)], env=env,
                       capture_output=True, text=True)
    (d / f"{c}.log").write_text(r.stdout + r.stderr); return c, r.returncode, (time.time() - t) / 60


if len(sys.argv) > 6 or not all((d / f"{c}_{y}.nc").exists() for c, y in CITIES):
    print(f"{LABEL} {ENV} {time.strftime('%H:%M:%S')}", flush=True)
    with ThreadPoolExecutor(4) as ex:
        for c, rc, m in ex.map(one, sorted(CITIES, key=lambda cy: -os.path.getsize(OBS / f"{cy[0]}.parquet"))):
            print(f"  {c} rc={rc} {m:.1f} min", flush=True)
            if rc: raise RuntimeError(f"{c} failed, see {d}/{c}.log")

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
A = pd.concat(rows); A["win"] = pd.cut(A.hl, [-1, 5, 11, 17, 23], labels=["night", "morning", "afternoon", "evening"])
# internal: each sensor's fixed day (6-17) and night offset relative to its network, learned on odd days, removed on even days
A["odd"] = A.time.dt.dayofyear % 2 == 1; A["dn"] = np.where((A.hl >= 6) & (A.hl < 18), "d", "n")
offs = A[A.odd].groupby(["city", "site", "dn"]).e.mean().rename("o")
# relative to the network: the city-wide day/night bias is model error and stays in (Protocol 40: offsets centred per network)
offs = (offs - offs.groupby(level=["city", "dn"]).transform("mean")).rename("o")
A = A.join(offs, on=["city", "site", "dn"]); A["e_corr"] = A.e - A.o.fillna(0.0)
rm = lambda v: float(np.sqrt((v ** 2).mean()))


def summ(col, sub):
    return dict(rmse=rm(sub[col]), windows=sub.groupby("win", observed=True)[col].apply(rm).to_dict(),
                cities=sub.groupby("city")[col].apply(rm).to_dict())


ev = A[~A.odd]
S = dict(label=LABEL, env=ENV, n=int(len(A)), raw=summ("e", A), raw_even=summ("e", ev), offset_removed_even=summ("e_corr", ev))
A.to_parquet(d / "errors.parquet"); (d / "score.json").write_text(json.dumps(S, indent=1))
print(json.dumps({k: (S[k]["rmse"] if isinstance(S[k], dict) and "rmse" in S[k] else S[k]) for k in S}, default=str), flush=True)
print("ALL_DONE", flush=True)

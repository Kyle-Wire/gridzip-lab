"""Protocol 38 Part D: the Protocol 37 tables through the upgrades in physlib.causal.

python -m physics.sweep38.run [table ...]   -> results/physics/sweep38/<table>.json
python -m physics.sweep38.run experiments   -> results/physics/sweep38/experiments.json (river fast-loop pairs, V1 retro
                                               and the forecast for the pending bed-survey probe)
"""
import json, pathlib, subprocess, sys, time, multiprocessing as mp
import numpy as np
from physlib import causal as C, scan as S
from physics.sweep37 import tables as T
from physics.sweep37.run import SERIAL

RES = pathlib.Path(__file__).resolve().parents[2] / "results" / "physics"
OUT = RES / "sweep38"
# Inputs built with the measurement itself (the error is made from the same number): never graded as a clean lead.
USES_OBS = {"flood_river": {"bed_deficit": "model bed minus the lowest MEASURED stage", "hidden_bed": "built from the measured stage"},
            "flood_river_g3": {"bed_deficit": "model bed minus the lowest MEASURED stage"},
            "flood_tidal": {"onset_level_m": "the flood onset level is read from the sensor record", "onset_skill": "scored against the sensor record"},
            "ground": {"ring_signed": "difference of InSAR readings around the station", "ring_sd": "spread of InSAR readings around the station"}}
OBS_SD = {"flood_surge": ("mark_uncertainty_ft", 0.3048)}          # stated measurement scatter: (input, factor to y units)
MIN_PIP = 0.8                                                       # Protocol 38 A3


def one(key):
    t0 = time.time(); t = next(f for f in T.BUILDERS if f.__name__ == key)(); y, X, g = np.asarray(t["y"], float), t["X"], t["group"]
    X = {k: np.asarray(v, float) for k, v in X.items()}; n = len(y); c, G = S._codes(g, n); serial = key in SERIAL
    order = None if not serial else (np.asarray(t["time"]) if t["time"] is not None else np.arange(n))
    r37 = json.loads((RES / "sweep37" / f"{key}.json").read_text()); sig = r37["screen"]["signals"] if r37.get("screen") else {}
    out = dict(key=key, model=t["model"], title=t["title"], unit=t["unit"], n=n, n_groups=G, group_name=t["group_name"], n_inputs=len(X),
               typical=C._typ(y), mde=C.mde(n, G, levels=2 if G else 1), uses_obs=USES_OBS.get(key, {}))
    if X:
        out["leak"] = C.leak_check(X, y, t["pred"])
        out["bma"] = C.bma(y, X, g, order=order)
        out["graph"] = C.graph(y, X, g, order=order, shift=serial, seed=38)
        out["screen"] = {k: dict(rho=v["rho"], level=v["level"], q=v["q"], p=v["p"]) for k, v in sig.items()}     # Protocol 37 values, for the "can this table see it" panel
        rank = sorted(sig, key=lambda k: (sig[k]["q"] > 0.05, sig[k]["p"] > 0.05, -abs(sig[k]["rho"])))
        cand = list(dict.fromkeys(rank[:1] + out["graph"]["direct"] + [k for k, v in out["bma"]["pip"].items() if v >= 0.5]))[:6]
        out["gain"] = {k: C.gain_forecast(y, X[k], g, n_boot=300, seed=38) for k in cand}
        if rank:
            k = rank[0]; gn = out["gain"][k]; pip = out["bma"]["pip"].get(k, 0.0)
            checks = {"survives a group-aware test": bool(sig[k]["q"] <= 0.05 or pip >= MIN_PIP),
                      "direct in the cause graph": bool(out["graph"]["inputs"].get(k, {}).get("direct", False)),
                      "not built from the measurement": bool(k not in out["uses_obs"] and not out["leak"][k]["leak"]),
                      "a fix would buy at least 10 % of the typical miss": bool(gn["share"] >= 0.10 and gn["lo"] > 0),
                      "at least 6 groups": bool(G >= 6)}
            s = sum(checks.values()); out["lead"] = dict(input=k, rho=sig[k]["rho"], q=sig[k]["q"], pip=pip, checks=checks, score=s,
                                                         grade="A" if s == 5 else "B" if s >= 3 else "C")
    if t["pred"] is not None:
        sd = None
        if key in OBS_SD: sd = X[OBS_SD[key][0]] * OBS_SD[key][1]
        out["contrast"] = C.contrast(y, np.asarray(t["pred"], float), sd, g, seed=38)
    shape(key, out)
    out["seconds"] = round(time.time() - t0, 1); OUT.mkdir(parents=True, exist_ok=True)
    (OUT / f"{key}.json").write_text(json.dumps(out, indent=1, default=float))
    L = out.get("lead"); print(f"{key}: {out['seconds']}s lead={L and (L['input'], L['grade'], L['score'])} direct={out.get('graph', {}).get('direct')} "
                               f"pip>=.8={[k for k, v in out.get('bma', {}).get('pip', {}).items() if v >= MIN_PIP]}", flush=True)


def shape(key, out=None):
    """A6 (V4b): the any-shape read per input, and what a bent (binned) fix would buy for the inputs it finds."""
    t = next(f for f in T.BUILDERS if f.__name__ == key)(); y, X, g = np.asarray(t["y"], float), {k: np.asarray(v, float) for k, v in t["X"].items()}, t["group"]
    n = len(y); serial = key in SERIAL; order = None if not serial else (np.asarray(t["time"]) if t["time"] is not None else np.arange(n))
    save = out is None
    if save: out = json.loads((OUT / f"{key}.json").read_text())
    if X:
        sh = C.shape_screen(y, X, g, seed=38, order=order, shift=serial); out["shape"] = sh
        found = [k for k, v in sh["inputs"].items() if v["fam_p"] <= 0.05][:4]
        out["gain_bins"] = {k: C.gain_forecast(y, X[k], g, n_boot=300, seed=38, bins=5) for k in found}
        for k in found:
            if k not in out.get("gain", {}): out.setdefault("gain", {})[k] = C.gain_forecast(y, X[k], g, n_boot=300, seed=38)
        lin = out.get("screen", {})
        print(key, "bent:", [(k, round(sh["inputs"][k]["fam_p"], 3), sh["inputs"][k]["level"], "lin q %.2f" % lin.get(k, {}).get("q", 9),
                              "bins %.0f%% line %.0f%%" % (100 * out["gain_bins"][k]["share"], 100 * out["gain"][k]["share"])) for k in found], flush=True)
    if save: (OUT / f"{key}.json").write_text(json.dumps(out, indent=1, default=float))
    return out


def _git(ref, path): return subprocess.run(["git", "-C", "/home/user/FloodSim", "show", f"{ref}:{path}"], capture_output=True, text=True, check=True).stdout


def experiments():
    B = "origin/claude/project-thread-luostt"; base = "benchmarks/cycles/c2/"
    S0 = {s["id"]: s for s in json.loads(_git(B, base + "triage/c2-sites.json"))}
    F = {f["id"]: f for f in json.loads(_git(B, base + "fast/results/20261209_230946/fast.json"))["sites"]}
    BS = {s["site"]: s for s in json.loads(_git(B, base + "bedsurvey/bedsurvey.json"))["sites"]}
    for f in json.loads(_git(B, base + "fast/results/20261208_210537/fast.json"))["sites"]:      # the G1 probe file: CO and SD live only here
        F.setdefault(f["id"], dict(f, bridge=f.get("bridge", False), G3=BS.get(f["id"], {}).get("errorG3")))
        if F[f["id"]].get("G1") is None: F[f["id"]]["G1"] = f.get("G1")
    ids = [i for i in F if i in S0]; out = {}

    def inputs(I):
        X = dict(bed_deficit=[S0[i]["deficit"] for i in I], slope=[S0[i]["slope"] for i in I], drainage_km2=[S0[i]["areaKm2"] for i in I],
                 bridge=[float(F[i]["bridge"]) for i in I], width_m=[S0[i]["Wm"] or S0[i]["W3bf"] for i in I], bankfull_depth=[S0[i]["D3bf"] for i in I])
        if all(i in BS for i in I): X["surveyed_bed_deficit"] = [BS[i]["trueDeficit"] for i in I]
        return X
    for a, b, label in (("A", "G3", "channel roughness fix G3 (kept)"), ("A", "G1", "bed carve G1 (dropped)"), ("G3", "G13", "carve on top of G3 (dropped)"), ("G3", "G32", "bridge scour (dropped)")):
        I = [i for i in ids if F[i].get(a) is not None and F[i].get(b) is not None]
        out[f"{a}_to_{b}"] = dict(label=label, sites=I, before=[F[i][a] for i in I], after=[F[i][b] for i in I], **C.delta_screen([F[i][a] for i in I], [F[i][b] for i in I], inputs(I), seed=38))
    # V1 retro: what the pre-fix table alone forecast for the G1 probe (measured gain 0.061 m at CO, SD, WV, NY)
    all23 = list(S0); e = np.array([np.median([m["e"] for m in S0[i]["meas"]]) for i in all23]); d = np.array([S0[i]["deficit"] for i in all23])
    probe = np.isin(all23, ["09143000", "06402430", "03202750", "04276842"])
    out["retro_G1"] = dict(measured_gain=0.061, bar=0.10, measured_before=float(np.median(np.abs([F[i]["A"] for i in F if F[i].get("G1") is not None]))), measured_after=float(np.median(np.abs([F[i]["G1"] for i in F if F[i].get("G1") is not None]))),
                           table_before=C._typ(e[probe]),
                           fitted=C.gain_forecast(e, d, np.arange(len(e)), bar=0.10, subset=probe, n_boot=2000, seed=38),
                           capped=C.gain_forecast(e, d, np.arange(len(e)), cap=1.0, bar=0.10, subset=probe, n_boot=2000, seed=38))
    # Forward forecast, on record before the result: bed-survey probe G36 at MN, NH, NY (+ PA control), from G3 errors
    I = [i for i in ids if i in BS and F[i].get("G3") is not None]; e3 = np.array([F[i]["G3"] for i in I]); td = np.array([BS[i]["trueDeficit"] for i in I])
    pr = np.isin(I, ["05063398", "010965852", "04276842", "01452000"])
    out["forecast_G36"] = dict(sites=[i for i, p in zip(I, pr) if p], before=C._typ(e3[pr]), bar=0.10,
                               fitted=C.gain_forecast(e3, td, np.arange(len(I)), bar=0.10, subset=pr, n_boot=2000, seed=38),
                               capped=C.gain_forecast(e3, td, np.arange(len(I)), cap=1.0, bar=0.10, subset=pr, n_boot=2000, seed=38),
                               note="made 10 Dec before the G36 probe result was read; cap = the survey carve lowers the water by at most the surveyed deficit")
    grid = {round(float(k), 2): C.gain_forecast(e3, td, np.arange(len(I)), cap=float(k), bar=0.10, subset=pr, n_boot=500, seed=38) for k in np.arange(0.1, 1.01, 0.1)}
    kb = max(grid, key=lambda k: grid[k]["gain"]); out["forecast_G36"]["best_cap"] = dict(k=kb, **grid[kb]); out["forecast_G36"]["by_cap"] = {k: v["gain"] for k, v in grid.items()}
    (OUT / "experiments.json").write_text(json.dumps(out, indent=1, default=float))
    for k, v in out.items():
        if "fam_p" in v: print(k, "n", v["n"], "median gain", round(v["median_gain"], 3), "fam_p", round(v["fam_p"], 3), {a: (round(b["rho"], 2), round(b["p"], 3)) for a, b in v["inputs"].items()})
        else: print(k, json.dumps({a: (b if not isinstance(b, dict) else {q: round(w, 3) for q, w in b.items() if isinstance(w, float)}) for a, b in v.items()}, default=str)[:700])


if __name__ == "__main__":
    keys = sys.argv[1:] or [f.__name__ for f in T.BUILDERS]
    if "experiments" in keys: experiments(); keys.remove("experiments")
    if "shape" in keys:
        keys.remove("shape"); keys = keys or [f.__name__ for f in T.BUILDERS]
        with mp.Pool(4) as P: P.map(shape, keys)
    elif keys:
        with mp.Pool(4) as P: P.map(one, keys)

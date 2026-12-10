"""Loop cycle 3: the record of gain forecasts against what fixes really bought.
python -m physics.sweep38.calibration -> results/physics/sweep38/calibration.json
Retro pairs are computed from the table as it stood BEFORE the fix (they were not written down in advance, and say
so). Forward forecasts are written here before the result exists and scored later by adding `measured`."""
import json, pathlib, subprocess
import numpy as np
from physlib import causal as C

OUT = pathlib.Path(__file__).resolve().parents[2] / "results/physics/sweep38"
def wget(p): return json.loads(subprocess.run(["git", "-C", "/home/user/WindSim", "show", f"origin/claude/project-thread-fnbdyl:docs/validation/wind_c2/{p}"], capture_output=True, text=True, check=True).stdout)
def pick(f): return dict(forecast=f["gain"], lo=f["lo"], hi=f["hi"])


if __name__ == "__main__":
    E = json.loads((OUT / "experiments.json").read_text()); S = json.loads((OUT / "experiments_sites.json").read_text()) if (OUT / "experiments_sites.json").exists() else {}
    P = []
    # wind, T21 at 8 cells/H, same 105 points, seeds averaged
    av = lambda ps: np.mean([wget(p)["residual"] for p in ps], 0); ctx = wget("t6/w0/score.json")["ctx"]; X = {k: np.asarray(v, float) for k, v in ctx.items()}
    y0, y3, y8 = av(["t6/w0/score.json", "t6/seed1_w0/score.json"]), av(["t6/w3/score.json", "t6/seed1_w3/score.json"]), av(["t8/blocks_s1.303_seed0/score.json", "t8/blocks_s1.303_seed1/score.json"])
    P.append(dict(id="wind slip walls", model="Wind", unit="ln", kind="retro", what="slip walls (aimed at the near-wall miss)", term="near_wall", before=C._typ(y0), measured=C._typ(y0) - C._typ(y3),
                  **pick(C.gain_forecast(y0, X["near_wall"], None, n_boot=1000, seed=38))))
    P.append(dict(id="wind inflow turbulence", model="Wind", unit="ln", kind="retro", what="inflow turbulence fix (aimed at the lee side)", term="lee_wall (bent)", before=C._typ(y3), measured=C._typ(y3) - C._typ(y8),
                  **pick(C.gain_forecast(y3, X["lee_wall"], None, n_boot=1000, seed=38, bins=5))))
    # river
    r = E["retro_G1"]; P.append(dict(id="river bed carve G1", model="Flood", unit="m", kind="retro", what="bed carve G1 (4 gauges)", term="bed_deficit (capped)", before=r["measured_before"], measured=r["measured_gain"], **pick(r["capped"])))
    g = E["G3_to_G13"]; from physics.sweep38.run import _git
    S0 = {q["id"]: q for q in json.loads(_git("origin/claude/project-thread-luostt", "benchmarks/cycles/c2/triage/c2-sites.json"))}
    eb, ea = np.array(g["before"]), np.array(g["after"]); d = np.array([S0[i]["deficit"] for i in g["sites"]])
    P.append(dict(id="river carve on top of G3 (G13)", model="Flood", unit="m", kind="retro", what="bed carve on top of the roughness fix (8 gauges)", term="bed_deficit (capped)", before=C._typ(eb), measured=C._typ(eb) - C._typ(ea),
                  **pick(C.gain_forecast(eb, d, np.arange(len(eb)), cap=1.0, n_boot=1000, seed=38))))
    # forward, on record before the result
    f = E["forecast_G36"]; P.append(dict(id="river survey carve G36, K 1", model="Flood", unit="m", kind="forward", made="2026-12-10", what="surveyed-bed carve, full (4 gauges)", term="surveyed deficit (cap 1.0)", before=f["before"], measured=None, **pick(f["capped"])))
    b = f["best_cap"]; P.append(dict(id="river survey carve G36, K 0.4", model="Flood", unit="m", kind="forward", made="2026-12-10", what="surveyed-bed carve, partial K 0.4", term="surveyed deficit (cap 0.4)", before=f["before"], measured=None, forecast=b["gain"], lo=b["lo"], hi=b["hi"]))
    P.append(dict(id="wind lee fix T9", model="Wind", unit="ln", kind="forward", made="2026-12-10", what="lee-side fix T9 (best case)", term="lee_wall (bent)", before=C._typ(y8), measured=None,
                  **pick(C.gain_forecast(y8, X["lee_wall"], None, n_boot=1000, seed=38, bins=5))))
    P.append(dict(id="wind side-wall switch", model="Wind", unit="ln", kind="forward", made="2026-12-10", what="side-wall switch, not built yet (best case)", term="side_wall (bent)", before=C._typ(y8), measured=None,
                  **pick(C.gain_forecast(y8, X["side_wall"], None, n_boot=1000, seed=38, bins=5))))
    # scored 10 Dec 12:44 PM ET from the wind thread's T9 tables (seed 0; before = t8 seed 0, 0.309): the forecast was written at 12:25 PM ET
    t9 = next(q for q in P if q["id"] == "wind lee fix T9"); s0 = C._typ(wget("t8/blocks_s1.303_seed0/score.json")["residual"])
    t9.update(id="wind lee fix T9, Cs 0.076", what="lee-side fix T9, Cs 0.076 (lee points improved)", measured=s0 - C._typ(wget("t9/cs0.076/score.json")["residual"]), scored="2026-12-10")
    P.insert(P.index(t9) + 1, dict(t9, id="wind lee fix T9, Cs 0.05", what="lee-side fix T9, Cs 0.05 (tuner's pick, on its bound)", measured=s0 - C._typ(wget("t9/cs0.05/score.json")["residual"])))
    y9 = np.asarray(wget("t9/cs0.076/score.json")["residual"], float)
    P.append(dict(id="wind side-wall switch on Cs 0.076", model="Wind", unit="ln", kind="forward", made="2026-12-10", what="side-wall switch on the Cs 0.076 run (best case)", term="side_wall (bent)", before=C._typ(y9), measured=None,
                  **pick(C.gain_forecast(y9, X["side_wall"], None, n_boot=1000, seed=38, bins=5))))
    for p in P:
        p["inside"] = None if p["measured"] is None else bool(p["lo"] <= p["measured"] <= p["hi"])
        print(f"{p['id']:32s} {p['kind']:7s} before {p['before']:.3f} forecast {p['forecast']:+.3f} ({p['lo']:+.3f}..{p['hi']:+.3f}) measured {p['measured'] if p['measured'] is None else round(p['measured'], 3)} inside {p['inside']}")
    (OUT / "calibration.json").write_text(json.dumps(P, indent=1, default=float))

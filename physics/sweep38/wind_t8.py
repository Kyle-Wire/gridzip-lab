"""Loop cycle 2 help for the wind thread: T21 1H residual tables at 8 cells/H (CPU), bounce-back walls (t6 w0)
vs slip walls + inflow fix (t8), from WindSim branch claude/project-thread-fnbdyl. One tunnel case, 105 points,
two seeds of the same points: the seeds are averaged per point (they are not independent groups).
python -m physics.sweep38.wind_t8 -> results/physics/sweep38/wind_t8.json.  residual = ln(measured / model): + means model too slow."""
import json, pathlib, subprocess
import numpy as np
from physlib import causal as C, scan as S

REF = "origin/claude/project-thread-fnbdyl"; B = "docs/validation/wind_c2/"
OUT = pathlib.Path(__file__).resolve().parents[2] / "results/physics/sweep38/wind_t8.json"
def get(p): return json.loads(subprocess.run(["git", "-C", "/home/user/WindSim", "show", f"{REF}:{B}{p}"], capture_output=True, text=True, check=True).stdout)


def read(label, y, X):
    sc = S.screen(y, X, None, n_perm=999, seed=38)["signals"]; sh = C.shape_screen(y, X, None, n_perm=999, seed=38)["inputs"]
    out = dict(label=label, n=len(y), typical=C._typ(y), mean=float(y.mean()), inputs={})
    for k in X:
        a, b = C.gain_forecast(y, X[k], None, n_boot=300, seed=38), C.gain_forecast(y, X[k], None, n_boot=300, seed=38, bins=5)
        out["inputs"][k] = dict(rho=sc[k]["rho"], fam_p=sc[k]["fam_p"], bent_fam_p=sh[k]["fam_p"], curve=sh[k]["curve"], line_share=a["share"], bins_share=b["share"])
    print(f"\n{label}: n {len(y)}, typical |ln| {out['typical']:.3f}, mean {out['mean']:+.3f}")
    for k, v in out["inputs"].items(): print(f"  {k:14s} rho {v['rho']:+.2f} fam p {v['fam_p']:.3f} bent {v['bent_fam_p']:.3f} bins {100 * v['bins_share']:+.0f}% line {100 * v['line_share']:+.0f}%  curve {[(round(c['x'], 2), round(c['y'], 2), c['n']) for c in v['curve']]}")
    return out


if __name__ == "__main__":
    w0 = [get("t6/w0/score.json"), get("t6/seed1_w0/score.json")]; w3 = [get("t8/blocks_s1.303_seed0/score.json"), get("t8/blocks_s1.303_seed1/score.json")]
    ctx = w3[0]["ctx"]; X = {k: np.asarray(ctx[k], float) for k in ("cells_to_wall", "near_wall", "side_wall", "lee_wall", "front_wall")}; X = {k: v for k, v in X.items() if np.ptp(v) > 0}
    same = all(np.allclose(w["ctx"]["x"], ctx["x"]) and np.allclose(w["ctx"]["y"], ctx["y"]) for w in w0 + w3); print("same points in all four runs:", same)
    y0 = np.mean([w["residual"] for w in w0], 0); y3 = np.mean([w["residual"] for w in w3], 0)
    R = dict(same_points=bool(same), seed_gap_w3=float(np.median(np.abs(np.subtract(w3[0]["residual"], w3[1]["residual"])))),
             walls0=read("bounce-back walls (t6 w0, seeds averaged)", y0, X), walls3=read("slip walls + inflow fix (t8, seeds averaged)", y3, X))
    R["change"] = C.delta_screen(np.abs(y0), np.abs(y3), X, seed=38); d = R["change"]
    print("\nbefore/after per point: mean gain", round(d["mean_gain"], 3), "helped", d["helped"], "of", d["n"], "fam p", round(d["fam_p"], 3), {k: (round(v["rho"], 2), round(v["p"], 3)) for k, v in d["inputs"].items()})
    nw = X["cells_to_wall"] <= 3
    for nm, y in (("walls0", y0), ("walls3", y3)): R[nm]["near3"] = dict(n=int(nw.sum()), mean_near=float(y[nw].mean()), mean_far=float(y[~nw].mean()), med_abs_near=float(np.median(np.abs(y[nw]))), med_abs_far=float(np.median(np.abs(y[~nw])))); print(nm, R[nm]["near3"])
    OUT.write_text(json.dumps(R, indent=1, default=float))

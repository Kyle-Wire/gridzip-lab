"""Loop help for the wind thread: T21 1H point files on grids that resolve the canyon (2 Dec GPU runs, before the
force fix and slip walls): f3_step12 G16/G24/G32 and f3_step15 RB_A16 (refined). Residual = ln(measured / model),
+ = model too slow. Wall context per point comes from the 8-cell sandbox table (same 105 points).
python -m physics.sweep38.wind_grids -> results/physics/sweep38/wind_grids.json"""
import io, json, pathlib, subprocess
import numpy as np, pandas as pd
from physlib import causal as C, scan as S

OUT = pathlib.Path(__file__).resolve().parents[2] / "results/physics/sweep38/wind_grids.json"
def show(ref, p): return subprocess.run(["git", "-C", "/home/user/WindSim", "show", f"{ref}:docs/validation/{p}"], capture_output=True, text=True, check=True).stdout

if __name__ == "__main__":
    b = json.loads(show("origin/claude/project-thread-fnbdyl", "wind_c2/t8/blocks_s1.303_seed0/score.json")); ctx = pd.DataFrame(b["ctx"]).round({"x": 3, "y": 3}); ctx["r8"] = b["residual"]; R = {}
    for run in ("f3_step12/G16", "f3_step12/G24", "f3_step12/G32", "f3_step15/RB_A16"):
        hp = pd.read_csv(io.StringIO(show("origin/main", f"{run}/points_1H_HP.csv"))).round({"x": 3, "y": 3}); d = hp.merge(ctx, on=["x", "y"], how="inner"); d["e"] = np.log(d.speed_obs / d.speed_pred)
        vp = pd.read_csv(io.StringIO(show("origin/main", f"{run}/points_1H_VP.csv"))); vp["e"] = np.log(vp.speed_obs / vp.speed_pred)
        y = d.e.values; can = (d.y <= 0.02).values; X = {k: d[k].values.astype(float) for k in ("cells_to_wall", "near_wall", "side_wall", "lee_wall", "front_wall", "x", "y")}; X["speed_obs"] = d.speed_obs.values
        sc = S.screen(y, X, None, n_perm=999, seed=38)["signals"]; sh = C.shape_screen(y, X, None, n_perm=999, seed=38)["inputs"]
        r = dict(n=len(d), typical=C._typ(y), mean=float(y.mean()), hit=float((np.abs(y) < np.log(1.25)).mean()), canyon_mean=float(y[can].mean()), canyon_med=float(np.median(y[can])), other_mean=float(y[~can].mean()), other_typ=C._typ(y[~can]),
                 vp=[(float(z), float(e)) for z, e in vp.groupby("z").e.mean().items()], inputs={})
        print(f"\n{run}: n {len(d)}, median |ln| {r['typical']:.3f}, mean {r['mean']:+.3f}, within 25 % {100 * r['hit']:.0f} %; canyon rows mean {r['canyon_mean']:+.2f} (median {r['canyon_med']:+.2f}), other 85 mean {r['other_mean']:+.2f}")
        print("   vertical profile at y 0, mean ln by height:", [(round(z, 2), round(e, 2)) for z, e in r["vp"]])
        for k in X:
            g = C.gain_forecast(y, X[k], None, n_boot=300, seed=38, bins=5); r["inputs"][k] = dict(rho=sc[k]["rho"], fam_p=sc[k]["fam_p"], bent_fam_p=sh[k]["fam_p"], curve=sh[k]["curve"], bins_gain=g["gain"], bins_lo=g["lo"])
            if min(sc[k]["fam_p"], sh[k]["fam_p"]) <= 0.05: print(f"   {k:13s} rho {sc[k]['rho']:+.2f} p {sc[k]['fam_p']:.3f} bent {sh[k]['fam_p']:.3f} bins gain {g['gain']:+.3f} ({g['lo']:+.3f})", [(round(q['x'], 2), round(q['y'] + y.mean(), 2), q['n']) for q in sh[k]['curve']])
        v = y - y.mean(); r["level_fix_gain"] = C._typ(y) - C._typ(v); print(f"   removing the overall level ({y.mean():+.2f}) buys {r['level_fix_gain']:+.3f}; then within 25 %: {100 * float((np.abs(v) < np.log(1.25)).mean()):.0f} %")
        R[run] = r
    OUT.write_text(json.dumps(R, indent=1, default=float))

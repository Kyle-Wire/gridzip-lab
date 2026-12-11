"""Loop cycle 9 (11 Dec): the wind thread's T12 GPU table (T21 1H refined, 16 cells/H, walls off, force fix, height-shaped
inflow; WindSim branch claude/project-thread-fnbdyl docs/validation/wind_c2/t12) against RB_A16 (same grid, before both).
Residual e = ln(measured / model), + = model too slow. Blocks span y -0.05..0.05 and 0.15..0.25, so the street is
y 0.05..0.15 with its centre at 0.10; HP rows 0.06 and 0.14 sit 0.1 H off a wall, 0.08 and 0.12 at 0.3 H, 0.10 at the centre.
(1) roof contrast as in wind_roof.py. (2) screen + bent read with the wall context. (3) street cross-profile:
shape index M = mean speed at 0.3 H off the walls / speed at the centre, model and measured, per x; `rel_pred` = the model's
speed at a point over the model's mean across the street at that x (model-only input); ceilings for (a) the measured
cross-profile shape at the model's own street flux, (b) flux too.
PYTHONPATH=. python physics/sweep38/wind_t12.py -> results/physics/sweep38/wind_t12.json"""
import io, json, pathlib, subprocess, sys
import numpy as np, pandas as pd
from scipy import stats
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from physlib import causal as C, scan as S
import wind_roof as W
OUT = pathlib.Path(__file__).resolve().parents[2] / "results/physics/sweep38/wind_t12.json"; B = "origin/claude/project-thread-fnbdyl"
show = lambda ref, p: subprocess.run(["git", "-C", "/home/user/WindSim", "show", f"{ref}:docs/validation/{p}"], capture_output=True, text=True, check=True).stdout
typ = lambda v: float(np.median(np.abs(v))); hit = lambda v: float((np.abs(v) < np.log(1.25)).mean())

if __name__ == "__main__":
    b = json.loads(show(B, "wind_c2/t8/blocks_s1.303_seed0/score.json")); ctx = pd.DataFrame(b["ctx"]).round({"x": 3, "y": 3}).drop_duplicates(["x", "y"]); R = {}
    for name, ref, d in (("RB_A16", "origin/main", "f3_step15/RB_A16"), ("T12", B, "wind_c2/t12")):
        hp = pd.read_csv(io.StringIO(show(ref, f"{d}/points_1H_HP.csv"))).round({"x": 3, "y": 3}); hp["e"] = np.log(hp.speed_obs / hp.speed_pred)
        vp = pd.read_csv(io.StringIO(show(ref, f"{d}/points_1H_VP.csv"))).round({"x": 3, "z": 3}); vp["e"] = np.log(vp.speed_obs / vp.speed_pred)
        col = vp.groupby("x").apply(lambda g: pd.Series(dict(roof=g.e[g.z.isin([0.09, 0.11])].mean(), can=g.e[g.z.isin([0.03, 0.05, 0.07])].mean())), include_groups=False).reset_index(); cc = col[W.in_canyon_x(col.x)]
        r = dict(n=len(hp), typical=typ(hp.e), hit=hit(hp.e), mean=float(hp.e.mean()), roof_contrast=float((cc.roof - cc.can).mean()), roof=float(cc.roof.mean()), in_canyon=float(cc.can.mean()))
        m = hp.merge(ctx, on=["x", "y"], how="inner"); y = m.e.values; X = {k: m[k].values.astype(float) for k in ("cells_to_wall", "near_wall", "side_wall", "lee_wall", "front_wall", "x", "y")}
        sc = S.screen(y, X, None, n_perm=999, seed=38)["signals"]; sh = C.shape_screen(y, X, None, n_perm=999, seed=38)["inputs"]
        r["screen"] = {k: dict(rho=sc[k]["rho"], fam_p=sc[k]["fam_p"], bent_fam_p=sh[k]["fam_p"], gain_bins=C.gain_forecast(y, X[k], None, n_boot=300, seed=38, bins=5)["gain"]) for k in X}
        # the street
        s = hp[(hp.y >= 0.06) & (hp.y <= 0.14)].copy(); s["rel_pred"] = s.speed_pred / s.groupby("x").speed_pred.transform("mean"); s["rel_obs"] = s.speed_obs / s.groupby("x").speed_obs.transform("mean")
        s["off_wall"] = np.minimum(s.y - 0.05, 0.15 - s.y) / 0.1; full = s.groupby("x").filter(lambda g: len(g) == 5)
        prof = {}
        for x, g in full.groupby("x"):
            g = g.set_index("y"); M = lambda c: float((g[c][0.08] + g[c][0.12]) / 2 / g[c][0.10]); prof[float(x)] = dict(M_obs=M("speed_obs"), M_pred=M("speed_pred"), flux=float(g.speed_pred.sum() / g.speed_obs.sum()))
        P = pd.DataFrame(prof).T; r["street"] = dict(n=len(s), typical=typ(s.e), mean=float(s.e.mean()), by_row={float(k): float(v) for k, v in s.groupby("y").e.median().items()}, M_obs=float(P.M_obs.mean()), M_pred=float(P.M_pred.mean()),
                                                     M_entry=dict(obs=float(P.M_obs[P.index <= -0.1].mean()), pred=float(P.M_pred[P.index <= -0.1].mean())), M_rear=dict(obs=float(P.M_obs[P.index >= 0.06].mean()), pred=float(P.M_pred[P.index >= 0.06].mean())),
                                                     flux_ratio=float(P.flux.mean()), flux_entry=float(P.flux[P.index <= -0.1].mean()), flux_rear=float(P.flux[P.index >= 0.06].mean()), profiles=P.round(3).reset_index().to_dict("records"))
        ys, g = s.e.values, s.x.values
        scs = S.screen(ys, dict(rel_pred=s.rel_pred.values, off_wall=s.off_wall.values, y=s.y.values, speed_pred=s.speed_pred.values), g, n_perm=999, seed=38)["signals"]
        gf = C.gain_forecast(ys, s.rel_pred.values, g, n_boot=500, seed=38, bins=5)
        r["street"]["screen"] = {k: dict(rho=v["rho"], fam_p=v["fam_p"]) for k, v in scs.items()}; r["street"]["rel_pred_gain_street"] = {k: gf[k] for k in ("gain", "lo", "hi")}
        # ceilings on all 105 points. (a) shape: at each x with all 5 street rows, give the model the measured cross-profile at its own row sum
        e = hp.set_index(["x", "y"]).e.copy(); ea = e.copy(); eb = e.copy()
        for x, gx in full.groupby("x"):
            k = gx.speed_pred.sum() / gx.speed_obs.sum()
            for yy in gx.y: ea[(x, yy)] = -np.log(k); eb[(x, yy)] = 0.0
        r["ceiling_shape"] = dict(typical=typ(e) - typ(ea), hit=hit(ea) - hit(e), street_typical=typ(s.e) - typ(ea[[(a, c) for a, c in zip(full.x, full.y)]])); r["ceiling_shape_and_flux"] = dict(typical=typ(e) - typ(eb), hit=hit(eb) - hit(e))
        # (c) only the two 0.3 H rows moved to the measured ratio against the centre
        ec = e.copy()
        for x, gx in full.groupby("x"):
            gi = gx.set_index("y")
            for yy in (0.08, 0.12): ec[(x, yy)] = float(np.log(gi.speed_obs[yy] / (gi.speed_pred[0.10] * gi.speed_obs[yy] / gi.speed_obs[0.10])))
        r["ceiling_jet_rows"] = dict(typical=typ(e) - typ(ec), hit=hit(ec) - hit(e))
        R[name] = r; print(name, json.dumps({k: v for k, v in r.items() if k != "street"}, indent=1, default=float)); print(json.dumps({k: v for k, v in r["street"].items() if k != "profiles"}, indent=1, default=float)); print(P.round(2).T.to_string())
    OUT.write_text(json.dumps(R, indent=1, default=float))

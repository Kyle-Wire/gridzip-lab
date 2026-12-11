"""Loop help for the wind thread (10 Dec ~4 PM ET): the roof shear-layer lead on grids that resolve the canyon
(f3_step12 G24/G32, f3_step15 RB_A16; G16 for reference). T21 1H: 3 x 3 blocks of side H = 0.1 m, streets 0.1 m,
roof at z = 0.1. VP file = columns at y = 0 (through the block centres, so the points sit in the cross-flow canyons).
Residual e = ln(measured / model), + = model too slow.
(1) ceiling for a perfect fix of the profile contrast C = mean e at z 0.09-0.11 minus mean e at z 0.03-0.07,
    in contrast units and in HP median |ln| (the fix may touch only HP points inside a cross-flow canyon, |y| < 0.05
    and between blocks in x; their residual moves by the VP relation between z 0.01 and z 0.03-0.07 in the same column).
(2) does the y 0.04 row share the cause: its residual against the VP in-canyon and roof-level residual at the same x.
(3) shear-layer coordinate eta = (z - H) / (x - x_edge), x_edge = lee face of the block upwind.
python -m physics.sweep38.wind_roof -> results/physics/sweep38/wind_roof.json"""
import io, json, pathlib, subprocess
import numpy as np, pandas as pd
from scipy import stats

OUT = pathlib.Path(__file__).resolve().parents[2] / "results/physics/sweep38/wind_roof.json"; H = 0.1
def show(p): return subprocess.run(["git", "-C", "/home/user/WindSim", "show", f"origin/main:docs/validation/{p}"], capture_output=True, text=True, check=True).stdout
typ = lambda v: float(np.median(np.abs(v)))
def x_edge(x):                                                                  # lee face of the nearest block upwind (blocks centred -0.2, 0, 0.2)
    e = np.array([-0.15, 0.05, 0.25]); x = np.asarray(x, float); return np.array([e[e <= xi + 1e-9].max() if (e <= xi + 1e-9).any() else np.nan for xi in x])
def in_canyon_x(x): x = np.asarray(x); return ((x > -0.15) & (x < -0.05)) | ((x > 0.05) & (x < 0.15))

if __name__ == "__main__":
    R = {}; rng = np.random.default_rng(38); rows = []
    for run in ("f3_step12/G16", "f3_step12/G24", "f3_step12/G32", "f3_step15/RB_A16"):
        vp = pd.read_csv(io.StringIO(show(f"{run}/points_1H_VP.csv"))).round({"x": 3, "z": 3}); vp["e"] = np.log(vp.speed_obs / vp.speed_pred)
        hp = pd.read_csv(io.StringIO(show(f"{run}/points_1H_HP.csv"))).round({"x": 3, "y": 3}); hp = hp[(hp.speed_obs > 0) & (hp.speed_pred > 0)]; hp["e"] = np.log(hp.speed_obs / hp.speed_pred)
        col = vp.groupby("x").apply(lambda g: pd.Series(dict(roof=g.e[g.z.isin([0.09, 0.11])].mean(), can=g.e[g.z.isin([0.03, 0.05, 0.07])].mean(), ped=g.e[g.z == 0.01].mean(), above=g.e[g.z >= 0.15].mean())), include_groups=False).reset_index()
        col["C"] = col.roof - col.can; col["canyon"] = in_canyon_x(col.x); col["x_le"] = (col.x - x_edge(col.x)) / H
        cc = col[col.canyon]; xs = cc.C.values; bs = [xs[rng.integers(0, len(xs), len(xs))].mean() for _ in range(2000)]
        # pedestrian level follows the in-canyon layer? slope of ped on can across columns
        sl = stats.linregress(cc.can, cc.ped); rho_pc = stats.spearmanr(cc.can, cc.ped); mid = (cc.x_le > 0.2) & (cc.x_le < 0.8)
        # HP ceiling: canyon points on the pedestrian plane lose (slope x column in-canyon excess); everything else untouched
        y = hp.e.values.copy(); tgt = (np.abs(hp.y.values) < 0.05) & in_canyon_x(hp.x.values); cm = cc.set_index("x").can; near = np.array([cm.index[np.abs(cm.index - xi).argmin()] for xi in hp.x.values])
        new = y.copy(); new[tgt] = y[tgt] - sl.slope * cm.loc[near[tgt]].values; g = typ(y) - typ(new); gb = []
        for _ in range(1000):
            i = rng.integers(0, len(y), len(y)); gb.append(typ(y[i]) - typ(new[i]))
        perfect = y.copy(); perfect[tgt] = 0.0                                   # hard upper bound: every touched point made exact
        row = hp[np.isclose(hp.y, 0.04)].merge(col, on="x", how="inner")
        r_can = stats.spearmanr(row.e, row.can) if len(row) > 3 else None; r_roof = stats.spearmanr(row.e, row.roof) if len(row) > 3 else None
        R[run] = dict(columns=col.round(3).to_dict("records"), contrast=float(cc.C.mean()), mid_canyon=dict(can=float(cc.can[mid].mean()), ped=float(cc.ped[mid].mean()), roof=float(cc.roof[mid].mean())), wall_side=dict(can=float(cc.can[~mid].mean()), ped=float(cc.ped[~mid].mean()), roof=float(cc.roof[~mid].mean())), roof_over_blocks=float(col.roof[~col.canyon].mean()), contrast_lo=float(np.quantile(bs, 0.1)), contrast_hi=float(np.quantile(bs, 0.9)), roof=float(cc.roof.mean()), canyon=float(cc.can.mean()), ped=float(cc.ped.mean()), above=float(col.above.mean()),
                      contrast_canyon_cols=float(col.C[col.canyon].mean()), contrast_other_cols=float(col.C[~col.canyon].mean()) if (~col.canyon).any() else None, n_canyon_cols=int(col.canyon.sum()),
                      ped_on_canyon_slope=float(sl.slope), ped_on_canyon_rho=float(rho_pc.statistic), hp_typ=typ(y), hp_touched=int(tgt.sum()), hp_gain=float(g), hp_gain_lo=float(np.quantile(gb, 0.1)), hp_gain_hi=float(np.quantile(gb, 0.9)), hp_gain_bound=typ(y) - typ(perfect),
                      row004=dict(n=len(row), mean=float(row.e.mean()), x=row.x.tolist(), e=row.e.round(3).tolist(), rho_canyon=None if r_can is None else float(r_can.statistic), rho_roof=None if r_roof is None else float(r_roof.statistic)))
        for _, q in row.iterrows(): rows.append(dict(run=run, x=q.x, e=q.e, can=q.can, roof=q.roof))
        v = R[run]; print(f"\n{run}: contrast {v['contrast']:+.2f} ({v['contrast_lo']:+.2f}..{v['contrast_hi']:+.2f}); roof {v['roof']:+.2f}, in-canyon {v['canyon']:+.2f}, z 0.01 {v['ped']:+.2f}, above {v['above']:+.2f}; canyon cols {v['n_canyon_cols']} C {v['contrast_canyon_cols']:+.2f}, other cols {v['contrast_other_cols']}")
        print(f"   z 0.01 on in-canyon across columns: slope {sl.slope:+.2f}, rho {rho_pc.statistic:+.2f}; HP median |ln| {v['hp_typ']:.3f}, points touched {v['hp_touched']}, gain {g:+.3f} ({v['hp_gain_lo']:+.3f}..{v['hp_gain_hi']:+.3f}), hard bound {v['hp_gain_bound']:+.3f}")
        print(f"   y 0.04 row: n {len(row)}, mean {row.e.mean():+.2f}, rho with in-canyon {v['row004']['rho_canyon']}, with roof {v['row004']['rho_roof']}"); print("   mid-canyon (x_le 0.3-0.7):", {k: round(q, 2) for k, q in v["mid_canyon"].items()}, " beside the walls (0.1, 0.9):", {k: round(q, 2) for k, q in v["wall_side"].items()}, " roof level over the blocks:", round(v["roof_over_blocks"], 2))
    A = pd.DataFrame(rows); A = A[A.run != "f3_step12/G16"]
    if len(A):
        for k in ("e", "can", "roof"): A[k + "_c"] = A[k] - A.groupby("run")[k].transform("mean")
        R["row004_pooled"] = dict(n=len(A), rho_canyon=float(stats.spearmanr(A.e_c, A.can_c).statistic), rho_roof=float(stats.spearmanr(A.e_c, A.roof_c).statistic)); print("\npooled y 0.04 (grid-centred, 24 up):", R["row004_pooled"])
        byx = A.groupby("x")[["e", "can", "roof"]].mean().round(2); print(byx.to_string()); R["row004_by_x"] = byx.reset_index().to_dict("records")
    OUT.write_text(json.dumps(R, indent=1, default=float))

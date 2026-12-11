"""Loop help for the fire threads: fresh M5 spread error tables (FireSim branch claude/project-thread-duioh2,
results/error_tables/<fire>_M5.npz; 4 usable fires) through the tiled check (36 rotated tiles per fire).
python -m physics.sweep38.fire_m5 -> results/physics/sweep38/fire_m5.json. Shapes to look at, not graded leads (4 fires)."""
import io, json, pathlib, subprocess
import numpy as np
from physlib import causal as C, scan as S
from physics.sweep37 import tables as T

OUT = pathlib.Path(__file__).resolve().parents[2] / "results/physics/sweep38"; REF = "origin/claude/project-thread-duioh2"


def m5(fire):
    b = subprocess.run(["git", "-C", str(T.FIRESIM), "show", f"{REF}:results/error_tables/{fire}_M5.npz"], capture_output=True, check=True).stdout
    return np.load(io.BytesIO(b), allow_pickle=True), f"{fire}_M5.npz"


if __name__ == "__main__":
    T._fire_npz = m5; t = T.fire_spread(); y = np.asarray(t["y"], float); X = {k: np.asarray(v, float) for k, v in t["X"].items()}; c, G = S._codes(t["group"], len(y))
    print("rows", len(y), "per fire", np.bincount(c), "over-burn share", float((y > 0).mean()), "miss share", float((y < 0).mean()))
    yt, Xt, gt, od, cnt = C.blocked(y, X, c, t["coords"], per_group=36); Xt = {k: v for k, v in Xt.items() if np.ptp(v) > 0}
    sc = S.screen(yt, Xt, gt, n_perm=999, seed=38, order=od, shift=True)["signals"]; sh = C.shape_screen(yt, Xt, gt, n_perm=999, seed=38, order=od, shift=True)["inputs"]
    gr = C.graph(yt, Xt, gt, order=od, shift=True, seed=38); old = json.loads((OUT / "tiled.json").read_text())["fire_spread"]["inputs"]
    R = dict(rows=len(y), tiles=len(yt), fires=G, per_fire=np.bincount(c).tolist(), typical=C._typ(y), direct=gr["direct"], inputs={})
    for k in Xt:
        R["inputs"][k] = dict(rho=sc[k]["rho"], fam_p=sc[k]["fam_p"], q=sc[k]["q"], bent_fam_p=sh.get(k, {}).get("fam_p"), curve=sh.get(k, {}).get("curve"), direct=gr["inputs"].get(k, {}).get("direct"),
                              a32_rho=old.get(k, {}).get("rho"), a32_fam_p=old.get(k, {}).get("fam_p"))
    print("tiles", len(yt), "direct", gr["direct"])
    for k, v in sorted(R["inputs"].items(), key=lambda q: (q[1]["fam_p"], q[1]["bent_fam_p"] or 1)):
        print(f"  {k:24s} rho {v['rho']:+.2f} fam p {v['fam_p']:.3f} bent {v['bent_fam_p'] if v['bent_fam_p'] is not None else 1:.3f} direct {v['direct']} | A32 rho {v['a32_rho'] if v['a32_rho'] is not None else float('nan'):+.2f} p {v['a32_fam_p'] if v['a32_fam_p'] is not None else float('nan'):.3f}")
    for k in [a for a, v in R["inputs"].items() if v["fam_p"] <= 0.05 or (v["bent_fam_p"] or 1) <= 0.05]: print(k, [(round(q["x"], 2), round(q["y"], 2), q["n"]) for q in R["inputs"][k]["curve"]])
    # per fire sign of the surviving links (row level, descriptive)
    from scipy.stats import spearmanr
    for k in ("distance_from_start_m", "buildings_100m"):
        if k in X: print(k, "per-fire rho", [round(float(spearmanr(X[k][c == g], y[c == g])[0]), 2) for g in range(G)])
    (OUT / "fire_m5.json").write_text(json.dumps(R, indent=1, default=float))

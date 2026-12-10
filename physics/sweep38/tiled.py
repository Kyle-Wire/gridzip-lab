"""Protocol 38C A9 (V8b): tables whose rows are neighbors in space, re-checked with 36 rotated tiles per group.
python -m physics.sweep38.tiled -> results/physics/sweep38/tiled.json"""
import json, pathlib
import numpy as np
from physlib import causal as C, scan as S
from physics.sweep37 import tables as T

OUT = pathlib.Path(__file__).resolve().parents[2] / "results/physics/sweep38"
KEYS = ["fire_spread", "wind_street", "flood_surge"]

if __name__ == "__main__":
    R = {}
    for key in KEYS:
        t = next(f for f in T.BUILDERS if f.__name__ == key)(); y = np.asarray(t["y"], float); X = {k: np.asarray(v, float) for k, v in t["X"].items()}
        c, G = S._codes(t["group"], len(y)); per = len(y) / G
        if per < 72: R[key] = dict(skipped=f"{per:.0f} rows per group: too few to tile (needs 72)"); print(key, R[key]); continue
        yt, Xt, gt, od, cnt = C.blocked(y, X, c, t["coords"], per_group=36); Xt = {k: v for k, v in Xt.items() if np.ptp(v) > 0}
        sc = S.screen(yt, Xt, gt, n_perm=999, seed=38, order=od, shift=True)["signals"]; sh = C.shape_screen(yt, Xt, gt, n_perm=999, seed=38, order=od, shift=True)["inputs"]
        gr = C.graph(yt, Xt, gt, order=od, shift=True, seed=38); old = json.loads((OUT / f"{key}.json").read_text())
        R[key] = dict(tiles=len(yt), groups=G, rows_per_tile=float(cnt.mean()), direct=gr["direct"], inputs={})
        for k in Xt:
            o = old.get("screen", {}).get(k, {}); ob = old.get("shape", {}).get("inputs", {}).get(k, {})
            R[key]["inputs"][k] = dict(rho=sc[k]["rho"], p=sc[k]["p"], fam_p=sc[k]["fam_p"], q=sc[k]["q"], bent_fam_p=sh.get(k, {}).get("fam_p"), row_q=o.get("q"), row_bent_fam_p=ob.get("fam_p"),
                                       direct=gr["inputs"].get(k, {}).get("direct"))
        print(f"\n{key}: {len(yt)} tiles in {G} groups, {cnt.mean():.0f} rows per tile; direct {gr['direct']}")
        for k, v in sorted(R[key]["inputs"].items(), key=lambda q: (q[1]["fam_p"], q[1]["bent_fam_p"] or 1)):
            print(f"  {k:24s} rho {v['rho']:+.2f} tile fam p {v['fam_p']:.3f} q {v['q']:.2f} bent {v['bent_fam_p'] if v['bent_fam_p'] is not None else 1:.3f} | row-level q {v['row_q'] if v['row_q'] is not None else float('nan'):.2f} bent {v['row_bent_fam_p'] if v['row_bent_fam_p'] is not None else float('nan'):.3f}")
    (OUT / "tiled.json").write_text(json.dumps(R, indent=1, default=float))

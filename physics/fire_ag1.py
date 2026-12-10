"""PROTOCOL-FIRE A58: AG1 green-farmland terms against M5's over-burned cells (exploration, no model change).

python physics/fire_ag1.py <runs>/ag1_cells --out results/ag1/cells.json
physics/fire_a45.py's search, over side only, with physlib.terms.AG1_CELL in place of SPREAD_A45 (fire constants, held-out
bits per fire, block bootstrap, within-fire permutation null). Planted check on ag_green; noise twin as A45. Lead rule as
A45: lowers held-out bits on >= 5 of 7 fires and keeps its sign on >= 5 of 7, both checks passing.
"""
import sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "physics"))
from physlib import terms as T  # noqa: E402

AG = ["ag", "ag_green", "ring_ag_green", "path_ag_green", "path_ag"]


def tiled():
    """A58a: the same over-side rows tiled (physlib.causal.blocked, 36 tiles per fire, tiles rotated), screened with
    scan.screen(order=, shift=True); an AG1 lead must also have fam_p <= 0.05 here, with the search's sign."""
    import json, numpy as np
    from physlib import causal as C, scan as S
    import fire_a45 as M
    d = sys.argv[1]; outp = Path(sys.argv[sys.argv.index("--out") + 1])
    Y, X, G, XY = [], {k: [] for k in AG + ["curing", "dline_global"]}, [], []
    for i, fz in enumerate(M.ORDER):
        z = np.load(Path(d) / f"{fz}_over.npz", allow_pickle=False)
        Y.append(z["y"]); G.append(np.full(len(z["y"]), i)); XY.append(np.c_[z["cx"], z["cy"]])
        for k in X: X[k].append(z[k].astype(float))
    y = np.concatenate(Y); X = {k: np.concatenate(v) for k, v in X.items()}; g = np.concatenate(G); xy = np.concatenate(XY)
    yt, Xt, gt, order, cnt = C.blocked(y, X, g, xy, per_group=36)
    res = S.screen(yt, Xt, gt, order=order, shift=True)
    out = json.loads(outp.read_text()) if outp.exists() else {}
    out["tiled_A58a"] = dict(tiles=int(len(yt)), per_group=36, signals=res["signals"], levels=res["levels"])
    outp.write_text(json.dumps(out, indent=1, default=float))
    print("tiled", {k: (round(v["rho"], 3), round(v["fam_p"], 3)) for k, v in res["signals"].items()}, flush=True)


if __name__ == "__main__":
    import fire_a45 as M
    T.SPREAD_A45 = T.AG1_CELL; M.PLANT.update(over="ag_green")
    if "--side" not in sys.argv: sys.argv += ["--side", "over"]
    M.main()
    tiled()

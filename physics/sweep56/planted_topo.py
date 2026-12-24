"""Protocol 56 section 3: topology (physlib.topo.blobs) vs the existing tools on planted residual fields.
python physics/sweep56/planted_topo.py [seeds] -> results/physics/sweep56/planted_topo.json"""
import json, sys, pathlib, numpy as np, warnings
from multiprocessing import Pool
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2]))
from physlib import topo as T, scan as S, causal as C
warnings.filterwarnings("ignore")
G, NPG = 6, 50; N_PERM = 99
PATS = ["N noise", "P1 hot spot", "P2 hot + cold spot", "P3 gradient", "P4 ring"]

def field(rng, pat):
    g = np.repeat(np.arange(G), NPG); xy = rng.uniform(0, 1, (G * NPG, 2)); e = rng.normal(size=G * NPG)
    i0 = np.flatnonzero(g == 0)
    def spot(cx, cy, amp, frac=0.06):
        d = np.hypot(xy[i0, 0] - cx, xy[i0, 1] - cy); m = int(round(frac * G * NPG)); sel = i0[np.argsort(d)[:min(m, len(i0))]]
        e[sel] += amp
    if pat == "P1 hot spot": spot(0.5, 0.5, 1.2)
    elif pat == "P2 hot + cold spot": spot(0.3, 0.3, 1.2); spot(0.75, 0.75, -1.2)
    elif pat == "P3 gradient": e += 1.2 * (xy[:, 0] - 0.5)
    elif pat == "P4 ring":
        d = np.hypot(xy[:, 0] - 0.5, xy[:, 1] - 0.5); e[(d > 0.25) & (d < 0.38)] += 1.0
    return e, xy, g

def one(args):
    pat, s = args; rng = np.random.default_rng(560000 + 1000 * PATS.index(pat) + s); e, xy, g = field(rng, pat); out = {}
    out["topology"] = T.blobs(e, xy, g, k=6, n_perm=N_PERM, seed=s)["fam_p"] <= 0.05
    out["local scan"] = T.local_scan(e, xy, g, k=6, n_perm=N_PERM, seed=s)["fam_p"] <= 0.05
    out["Moran (structure)"] = S.structure(e, xy, groups=g, k=8, n_perm=N_PERM, seed=s)["neighbour"]["p"] <= 0.05
    out["screen x,y"] = min(v["fam_p"] for v in S.screen(e, {"x": xy[:, 0], "y": xy[:, 1]}, g, n_perm=N_PERM, seed=s)["signals"].values()) <= 0.05
    sh = C.shape_screen(e, {"x": xy[:, 0], "y": xy[:, 1]}, g, n_perm=N_PERM, seed=s, min_groups=6)["inputs"]
    out["shape_screen x,y"] = bool(sh) and min(v["fam_p"] for v in sh.values()) <= 0.05
    return pat, out

if __name__ == "__main__":
    seeds = int(sys.argv[1]) if len(sys.argv) > 1 else 200
    pats = PATS
    with Pool(4) as pool: rows = pool.map(one, [(p, s) for p in pats for s in range(seeds)])
    res = {p: {} for p in pats}
    for p, o in rows:
        for k, v in o.items(): res[p][k] = res[p].get(k, 0) + v / seeds
    for p in pats: print(p, {k: round(v, 3) for k, v in res[p].items()})
    pathlib.Path("results/physics/sweep56").mkdir(parents=True, exist_ok=True)
    json.dump(dict(seeds=seeds, n_perm=N_PERM, n=G * NPG, groups=G, rates=res), open("results/physics/sweep56/planted_topo.json", "w"), indent=1)

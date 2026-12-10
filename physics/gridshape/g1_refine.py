"""G1 follow-up: FireSim level set at finer cells (head 30, 60, 120 cells) for the worst headings: the cheap fix."""
import json, math, os, sys
import numpy as np
sys.path.insert(0, os.environ.get("FIRESIM", "../firesim"))
from firesim.levelset import arrival
sys.path.insert(0, os.path.dirname(__file__))
import g1_fire as G
out = []
for Hc in (30.0, 60.0, 120.0):
    G.H = Hc
    for lb in (3.0, 6.0):
        for hd in (0.0, 15.0, 45.0):
            n = int(Hc * 1.15) + 6; ny = nx = 2 * n + 1; th = math.radians(hd)
            a, _ = arrival(np.full((ny, nx), 1.0), th, lb, 1.0, [(n, n, 0, 0)], Hc)
            ys, xs = np.mgrid[0:ny, 0:nx]; pos = np.c_[(xs - n).ravel(), (ys - n).ravel()].astype(float)
            t = np.where(np.isfinite(a), a, np.inf).ravel()
            out.append(dict(head_cells=Hc, lb=lb, heading=hd, **G.score(pos, t, th, lb))); print(out[-1], flush=True)
json.dump(out, open(sys.argv[1], "w"), indent=1)

"""Protocol 30 case G3: direction bias of bilinear semi-Lagrangian transport (HeatSim canopy.py's scheme).
A puff of one cell, 30 steps of 2.37 cells, wind heading 0..45 deg. Exact answer: the puff moves unchanged."""
import json, math, sys
import numpy as np
from scipy.ndimage import map_coordinates
out = []
for sig in (1.0, 3.0):
    for hd in (0, 15, 30, 45):
        n = 220; f = np.zeros((n, n)); yy, xx = np.mgrid[0:n, 0:n]; c0 = 30.0
        f = np.exp(-((xx - c0) ** 2 + (yy - c0) ** 2) / (2 * sig ** 2))
        th = math.radians(hd); dj, di = 2.37 * math.cos(th), 2.37 * math.sin(th)
        for _ in range(30):
            f = map_coordinates(f, [yy - di, xx - dj], order=1, mode="constant")
        m = f.sum(); cy = (f * yy).sum() / m; cx = (f * xx).sum() / m
        u = (xx - cx) * math.cos(th) + (yy - cy) * math.sin(th); v = -(xx - cx) * math.sin(th) + (yy - cy) * math.cos(th)
        sa = math.sqrt((f * u * u).sum() / m); sc = math.sqrt((f * v * v).sum() / m)
        out.append(dict(sigma0=sig, heading=hd, peak=float(f.max()), spread_along=sa, spread_across=sc, mass=float(m / (2 * math.pi * sig ** 2))))
        print(out[-1])
json.dump(out, open(sys.argv[1], "w"), indent=1)

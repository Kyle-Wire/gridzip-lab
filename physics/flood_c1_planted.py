"""Planted check for FLOOD_C1 (cycle 1 terms, before RT-3's levels are read): 38 synthetic RT-like sites with a planted
bed_law coefficient of -0.4 and 0.25 m noise; the search must name bed_law and recover b within 0.15.
python physics/flood_c1_planted.py"""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from physlib import guards as Q, terms as T, engine as E  # noqa: E402
rng = np.random.default_rng(26)
n = 38; A = np.exp(rng.uniform(np.log(13), np.log(1000), n)); q2 = A * np.exp(rng.uniform(np.log(0.05), np.log(1.2), n))
d = 0.3 * A ** 0.213 * 2; w = 2.7 * A ** 0.352 * 1.9; ctx = {"area_km2": A, "q2": q2, "d_bf": d, "w_bf": w, "dx": np.full(n, 2.0)}
x = T.FLOOD_C1[0].build(ctx); y = -0.4 * x + rng.normal(0, 0.25, n)
res = Q.analyse(T.FLOOD_C1, ctx, y, E.Grid(0.02, -5, 5), grammar=False, null_N=19)
print("winner", res["winner"]["terms"], res["winner"]["coef"], "null p", res["guards"]["null_bits_saved"]["p"])
ok = res["winner"]["terms"] == ["bed_law"] and abs(np.ravel(res["winner"]["coef"]["bed_law"])[0] + 0.4) <= 0.15
print("PLANTED", "RECOVERED" if ok else "MISSED"); sys.exit(0 if ok else 1)

"""Street ponding probe 3 (roofs drain to the sewer, RS): paired base/RS rows at 7 sensors, read with causal.delta_screen.
Inputs come from the round-2 rows (site geometry, written before the probe) and the probe-3 rows (base-run sewer state).
None is built from the sensor reading. 7 sites: exact permutation, smallest possible p is 1/5041."""
import csv, io, json, subprocess, sys, pathlib
import numpy as np
R = pathlib.Path(__file__).resolve().parents[2]; sys.path.insert(0, str(R))
from physlib import causal as C
g = lambda f: list(csv.DictReader(io.StringIO(subprocess.run(["git", "-C", str(R), "show", "origin/claude/project-thread-0nuguk:physics/pluvial_round2/" + f], capture_output=True, text=True, check=True).stdout)))
p3 = {r["sensor"]: r for r in g("probe3-rows.csv")}; r2 = {r["sensor"]: r for r in g("rows.csv")}
S = list(p3); f = lambda d, k: np.array([float(d[s][k] or "nan") for s in S])
obs, base, rs = f(p3, "sensor_in"), f(p3, "base_in"), f(p3, "rs_in")
X = {k: f(r2, k) for k in ("roof_share_pct", "near_dist_m", "near_D_m", "out_D_m", "inlets100", "grade_pct", "contrib_m2", "pool_m2", "hold_in", "above_spill_in", "rain10_inhr", "to_net_m3")}
X.update({k: f(p3, k) for k in ("roof_m3", "base_surch_s", "base_nodes_surch", "base_near_cfs")}); X["base_in"] = base
X = {k: v for k, v in X.items() if np.isfinite(v).all()}
out = dict(sensors=S, delta=C.delta_screen(base - obs, rs - obs, X))
drop = 1 - rs / base; share = X["roof_share_pct"] / 100
out["depth_drop_frac"] = dict(zip(S, drop.round(3))); out["roof_share"] = dict(zip(S, share.round(3))); out["drop_over_share"] = dict(zip(S, (drop / share).round(2)))
# what was forecast per sensor at the two limits, against what came out
for name, e in (("full", 1.0), ("half", 0.5)):
    pred = base * (1 - share) ** e; out["limit_" + name] = dict(pred=dict(zip(S, pred.round(2))), rmse_vs_rs=float(np.sqrt(np.mean((pred - rs) ** 2))))
out["depth_drop_in"] = dict(zip(S, (base - rs).round(2)))
from scipy.stats import spearmanr
out["drop_in_vs"] = {k: round(float(spearmanr(base - rs, v)[0]), 2) for k, v in X.items()}
out["left"] = dict(zip(S, (rs - obs).round(2)))
(R / "results/physics/sweep38/pluvial_rs.json").write_text(json.dumps(out, indent=1, default=float)); print(json.dumps(out, indent=1, default=float))

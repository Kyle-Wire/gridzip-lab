"""Protocol 30 compressor step: run the grid terms (physlib/grid_terms.py) on the G1 and G2 sandbox errors.
python physics/gridshape/p30_compressor.py > results/physics/gridshape_compressor.json"""
import json, math, sys
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT))
from physlib import engine as E, guards as Q
from physlib.grid_terms import GRID_TERMS
from physlib.engine import Term
R = ROOT / "results" / "physics"
decoy = lambda rng, n: Term("random", "decoy", "noise", "decoy", (), lambda c: rng.normal(size=n), physics=False)

def run(name, y, ctx, step):
    rng = np.random.default_rng(0); n = len(y)
    res = Q.analyse(GRID_TERMS + [decoy(rng, n)], ctx, y, E.Grid(step, -5, 5), grammar=False, null_N=19, bootstrap_B=0, name=name)
    gd = res["guards"]
    return dict(n=n, winner=res["winner"]["terms"], coef=res["winner"]["coef"], sd_before=res["sd_before"], sd_after=res["sd_after"],
                bits_saved_per_reading=res["bits_saved_per_reading"], null_p=gd.get("null_bits_saved", {}).get("p"),
                inclusion=gd.get("inclusion"))

out = {}
# G1: FireSim level set area error vs heading, length-to-breadth and flank width in cells
rows = [r for r in json.load(open(R / "gridshape_g1.json")) if r["method"].startswith("FireSim") and r["lb"] > 1]
rows += [dict(r, head=r["head_cells"]) for r in json.load(open(R / "gridshape_g1_refine.json"))]
def flank(r):
    H = r.get("head", 60.0); e = math.sqrt(r["lb"] ** 2 - 1) / r["lb"]; return H / (1 + e) / r["lb"]
y = np.log([r["area_ratio"] for r in rows])
ctx = dict(theta=np.radians([r["heading"] for r in rows]), n_cells=np.array([flank(r) for r in rows]))
out["G1_fire_levelset"] = run("g1", y, ctx, 0.002)
# G1 check: the cellular automata, where lattice shape is known to matter (does the compressor name it?)
allr = json.load(open(R / "gridshape_g1.json"))
for m in ("square CA, 16 directions", "hex CA, 12 directions"):
    rr = [r for r in allr if r["method"] == m and r["lb"] > 1]
    yy = np.log([r["area_ratio"] for r in rr]); yy = yy - np.array([np.mean([q["area_ratio"] and np.log(q["area_ratio"]) for q in rr if q["lb"] == r["lb"]]) for r in rr])
    dirs = [math.atan2(dy, dx) for dx in range(-2, 3) for dy in range(-2, 3) if (dx or dy) and math.gcd(abs(dx), abs(dy)) == 1] \
        if m.startswith("square") else [k * math.pi / 6 for k in range(12)]
    gap = [min(abs((math.radians(r["heading"]) - d + math.pi) % (2 * math.pi) - math.pi) for d in dirs) for r in rr]
    cc = dict(theta=np.radians([r["heading"] for r in rr]), n_cells=np.array([flank(dict(r, head=60.0)) for r in rr]),
              gap=np.array(gap), k_dirs=np.full(len(rr), float(len(dirs))))
    out["G1_" + m.split(",")[0].replace(" ", "_")] = run(m, yy, cc, 0.002)
# G2: FloodSim channel depth error vs angle and width in cells (steady runs only)
if (R / "gridshape_g2.jsonl").exists():
    g2 = [json.loads(l) for l in open(R / "gridshape_g2.jsonl") if l.strip()]
    for mode in ("wall", "bank"):
        rr = [r for r in g2 if r["mode"] == mode and abs(r["h"] / r["h_prev"] - 1) < 0.01]
        if len(rr) < 8: continue
        rr = [r for r in rr if r["width_cells"] >= 4]   # 2-cell channels nearly block: a different regime
        y = np.log([r["h"] / r["hn"] for r in rr])
        ctx = dict(theta=np.radians([r["theta"] for r in rr]), n_cells=np.array([r["width_cells"] for r in rr], float))
        out[f"G2_flood_{mode}"] = run("g2" + mode, y, ctx, 0.002)
print(json.dumps(out, indent=1, default=float))

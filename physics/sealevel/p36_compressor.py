"""Protocol 36 compressor step: sea-level terms on the FloodSim sea-level fast-loop misses (DEV gauges).
python physics/sealevel/p36_compressor.py [results/physics/sealevel_dev_score.json] > results/physics/sealevel_compressor.json"""
import json, sys
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT))
from physlib import engine as E, guards as Q
from physlib.sealevel_terms import FLOOD_SEALEVEL
from physlib.engine import Term

ESTUARY = {"8545240"}   # Philadelphia: 140 km up the dredged Delaware. Fixed before the run.
src = Path(sys.argv[1]) if len(sys.argv) > 1 and not sys.argv[1].startswith("--") else ROOT / "results/physics/sealevel_dev_score.json"
S = json.load(open(src))["stations"]
decoy = lambda rng, n: Term("random", "decoy", "noise", "decoy", (), lambda c: rng.normal(size=n), physics=False)


def rows():
    R, D = [], []
    for s in S:
        A = {a["y"]: a for a in s["annual"]}; ys = sorted(A)
        b0, b1 = s["s2"]["base"]; base = [y for y in ys if b0 <= y <= b1]
        mb = np.mean([A[y]["msl"] for y in base]); rb = np.mean([A[y]["mhhw"] - A[y]["msl"] for y in base])
        seas0 = np.mean([A[y]["seas"] for y in ys])
        def run9(y):
            w = [A[k]["msl"] for k in range(y - 4, y + 5) if k in A]; return A[y]["msl"] - np.mean(w)
        common = lambda y: dict(station=s["id"], year=float(y), gt=s["gt"], dmsl=A[y]["msl"] - mb, msl_var=run9(y),
                                seas=A[y]["seas"] - seas0, estuary=float(s["id"] in ESTUARY))
        for y in ys: R.append(dict(common(y), y_=A[y]["mhhw"] - A[y]["msl"] - rb))
        if "years" in s["s3"]:
            thr_h = s["s3"]["thresholdAboveMhhw"]; mb3 = None
            for q in s["s3"]["years"]:
                y = q["y"]
                D.append(dict(common(y), thr_h=thr_h, pred=q["pred"], range_anom=A[y]["mhhw"] - A[y]["msl"] - rb,
                              y_=float(np.log((q["obs"] + 0.5) / (q["pred"] + 0.5)))))
    return R, D


def run(name, rr, terms, step):
    n = len(rr); y = np.array([r["y_"] for r in rr]); keys = [k for k in rr[0] if k not in ("y_", "station")]
    ctx = {k: np.array([r[k] for r in rr]) for k in keys}; st = np.array([r["station"] for r in rr])
    ids = sorted(set(st)); folds = [(i, np.where(st != i)[0], np.where(st == i)[0]) for i in ids]
    res = Q.analyse(terms + [decoy(np.random.default_rng(0), n)], ctx, y, E.Grid(step, -8, 8), grammar=False, robust=True,
                    groups=st, folds=folds, null_N=19, bootstrap_B=0, name=name, blocks=[np.where(st == i)[0] for i in ids])
    gd = res["guards"]; mu = res["_mu"]
    per = {i: dict(n=int((st == i).sum()), mean_before=float(y[st == i].mean()), mean_after=float((y - mu)[st == i].mean()),
                   sd_before=float(y[st == i].std()), sd_after=float((y - mu)[st == i].std())) for i in ids}
    return dict(n=n, winner=res["winner"]["terms"], coef=res["winner"]["coef"], sd_before=res["sd_before"], sd_after=res["sd_after"],
                bits_saved_per_reading=res["bits_saved_per_reading"], null_p=gd.get("null_bits_saved", {}).get("p"),
                inclusion=gd.get("inclusion"), verdict=Q.verdict(res), transfers=res["transfers"],
                holdout=[dict(fold=h["fold"], transfers=h["transfers"]) for h in res["holdout"]], per_station=per,
                fitted=[dict(station=r["station"], year=r["year"], y=float(a), mu=float(b)) for r, a, b in zip(rr, y, mu)])


R, D = rows()
if "--planted" in sys.argv:   # tool check: plant a known nodal swing and a known range-growth effect; are they named?
    for r in R: r["y_"] += 0.02 * r["gt"] * np.cos(2 * np.pi * r["year"] / 18.61)
    for r in D: r["y_"] += 1.5 * r["range_anom"] / max(r["thr_h"], 0.05) * 10
T = {t.name: t for t in FLOOD_SEALEVEL}
out = {"source": str(src.name),
       "range": run("range", R, [T[k] for k in ("nodal_cycle", "depth_gain", "estuary_depth_gain", "secular_range", "estuary_secular", "sea_year", "seasonal_swing")], 0.001),
       "days": run("days", D, [T[k] for k in ("nodal_cycle", "sea_year", "seasonal_swing", "range_growth", "big_shift", "rare_floor")], 0.02)}
print(json.dumps(out, indent=1, default=float))

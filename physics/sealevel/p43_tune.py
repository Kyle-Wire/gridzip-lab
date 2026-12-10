"""Protocol 43: BO tunes the measured-sea anchor (window N, carry c) on the DEV rolling hindcast, then the compressor
reads the misses at the best setting.  python physics/sealevel/p43_tune.py [--planted] > results/physics/sealevel_p43.json"""
import json, sys
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT))
from physlib import bo_loop as B, engine as E, guards as Q
from physlib.sealevel_terms import FLOOD_SEALEVEL_FORECAST
from physlib.engine import Term

S = [s for s in json.load(open(ROOT / "results/physics/sealevel_dev_hind.json"))["stations"] if "hind" in s]
PLANT = "--planted" in sys.argv
ORIGINS = range(2005, 2021)


def curve(h, y):
    k = np.array(sorted(float(a) for a in h["curve"])); v = np.array([h["curve"][("%g" % a)] for a in k]); return float(np.interp(y, k, v))


def rows(N, c):
    R = []
    for s in S:
        h = s["hind"]; A = {a["y"]: a["msl"] for a in s["annual"]}
        for e in ORIGINS:
            a = h["anchor"].get(str(N), {}).get(str(e)); t = h["truth"].get(str(e))
            if a is None or t is None or h["trend30"].get(str(e)) is None or e not in A: continue
            m, ya = a; tgt = e + 3.0; lead = tgt - ya
            carry = curve(h, tgt) - curve(h, ya); pred = m + c * carry
            ys = [y for y in range(e - 29, e + 1) if y in A]; r30 = h["trend30"][str(e)]
            line = np.mean([A[y] for y in ys]) + r30 * (ya - np.mean(ys))            # the 30-yr trend line at the anchor middle
            win = [A[y] for y in range(e - N + 1, e + 1) if y in A]
            r10 = h["trend10"].get(str(e)); r10 = r30 if r10 is None else r10
            R.append(dict(station=s["id"], name=s["name"], origin=e, year=tgt, gt=s["gt"], lead=lead, anom=float(np.mean(win) - line),
                          last=float(A[e] - np.mean(win)), own_rate=r30, scen_rate=carry / lead, rate10=r10,
                          pred=pred, truth=t, raw=curve(h, tgt)))
    return R


def H(R, key="pred"):
    per = {}
    for r in R: per.setdefault(r["station"], []).append(abs(r[key] - r["truth"]))
    return float(np.median([np.median(v) for v in per.values()])), {k: float(np.median(v)) for k, v in per.items()}


def evaluate(x):
    N = int(min(15, max(1, round(x[0])))); c = float(x[1]); R = rows(N, c); y = np.array([r["truth"] - r["pred"] for r in R])
    if PLANT: y = y + 0.5 * np.array([r["anom"] for r in R])
    keys = ("year", "gt", "lead", "anom", "last", "own_rate", "scen_rate", "rate10")
    return {"score": H(R)[0], "residual": y, "ctx": {k: np.array([r[k] for r in R]) for k in keys}, "N": N, "c": c,
            "st": np.array([r["station"] for r in R])}


bounds = [[1, 15], [0, 2]]
t = B.tune(evaluate, bounds, budget=12, seed=0, start=[([5.0, 1.0], evaluate([5.0, 1.0]))])
best = t["best"]; st = best["st"]; ids = sorted(set(st))
folds = [(i, np.where(st != i)[0], np.where(st == i)[0]) for i in ids]
grid = E.Grid(0.001, -8, 8)
cab = B.compress_at_best(best["residual"], best["ctx"], FLOOD_SEALEVEL_FORECAST, grid, folds=folds, name="sea-level forecast")
decoy = Term("random", "decoy", "noise", "decoy", (), lambda c: np.random.default_rng(0).normal(size=len(st)), physics=False)
res = Q.analyse(FLOOD_SEALEVEL_FORECAST + [decoy], best["ctx"], best["residual"], grid, grammar=False, robust=True, groups=st,
                folds=folds, null_N=19, bootstrap_B=0, name="sea-level forecast", blocks=[np.where(st == i)[0] for i in ids])
gd = res["guards"]
# full table for the chart (cheap: every N at c = 1, and c sweep at the best N), computed after BO and not used by it
tableN = {N: H(rows(N, 1.0))[0] for N in range(1, 16)}
Nb = best["N"]; tableC = {round(c, 2): H(rows(Nb, c))[0] for c in np.arange(0, 2.01, 0.25)}
R5 = rows(5, 1.0); Rb = rows(best["N"], best["c"])
out = dict(planted=PLANT, n=len(st), gauges=len(ids),
           bo=dict(history=[dict(N=h["N"], c=h["c"], x=h["x"], score=h["score"]) for h in t["history"]], best=dict(N=best["N"], c=best["c"], score=best["score"]), on_bound=t["on_bound"]),
           built=dict(N=5, c=1.0, score=H(R5)[0], per_gauge=H(R5)[1]), raw_curve=dict(score=H(R5, "raw")[0], per_gauge=H(R5, "raw")[1]),
           best_per_gauge=H(Rb)[1], best_N_at_c1=min(tableN, key=tableN.get), table_N_at_c1=tableN, table_c_at_bestN=tableC,
           compressor=dict(named=cab["named"], verdict=cab["verdict"], transfers=cab["transfers"], bits_saved_per_reading=cab["bits_saved_per_reading"],
                           sd_before=cab["sd_before"], sd_after=cab["sd_after"]),
           guards=dict(winner=res["winner"]["terms"], coef=res["winner"]["coef"], null_p=gd.get("null_bits_saved", {}).get("p"),
                       inclusion=gd.get("inclusion"), verdict=Q.verdict(res), transfers=res["transfers"]),
           names={s["id"]: s["name"] for s in S},
           fitted=[dict(station=r["station"], origin=r["origin"], miss=r["pred"] - r["truth"]) for r in Rb])
print(json.dumps(out, indent=1, default=float))

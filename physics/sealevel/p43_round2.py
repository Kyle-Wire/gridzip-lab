"""Protocol 43 A1, round 2: BO over (window N, shrink s toward the 30-year trend line), leave-one-gauge-out adopt rule,
compressor at the pin.  python physics/sealevel/p43_round2.py [--planted] > results/physics/sealevel_p43_round2.json"""
import json, sys
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT))
from physlib import bo_loop as B, engine as E, guards as Q
from physlib.sealevel_terms import FLOOD_SEALEVEL_FORECAST
from physlib.engine import Term

SRC = next((a for a in sys.argv[1:] if a.endswith(".json")), str(ROOT / "results/physics/sealevel_dev_hind.json"))
S = [s for s in json.load(open(SRC))["stations"] if "hind" in s]
PLANT = "--planted" in sys.argv
PIN = next((tuple(map(float, a[6:].split(","))) for a in sys.argv[1:] if a.startswith("--pin=")), None)   # score a fixed (N, s) only
KEYS = ("year", "gt", "lead", "anom", "last", "own_rate", "scen_rate", "rate10")
_cache = {}


def curve(h, y):
    k = np.array(sorted(float(a) for a in h["curve"])); v = np.array([h["curve"]["%g" % a] for a in k]); return float(np.interp(y, k, v))


def rows(N, s_):
    if (N, s_) in _cache: return _cache[(N, s_)]
    R = []
    for s in S:
        h = s["hind"]; A = {a["y"]: a["msl"] for a in s["annual"]}
        for e in range(2005, 2021):
            a = h["anchor"].get(str(N), {}).get(str(e)); t = h["truth"].get(str(e)); r30 = h["trend30"].get(str(e))
            if a is None or t is None or r30 is None or e not in A: continue
            m, ya = a; tgt = e + 3.0; lead = tgt - ya; carry = curve(h, tgt) - curve(h, ya)
            ys = [y for y in range(e - 29, e + 1) if y in A]
            win = [A[y] for y in range(e - N + 1, e + 1) if y in A]
            anom = float(np.mean(win) - (np.mean([A[y] for y in ys]) + r30 * (ya - np.mean(ys))))
            r10 = h["trend10"].get(str(e)); r10 = r30 if r10 is None else r10
            R.append(dict(station=s["id"], origin=e, year=tgt, gt=s["gt"], lead=lead, anom=anom, last=float(A[e] - np.mean(win)),
                          own_rate=r30, scen_rate=carry / lead, rate10=r10, pred=m - s_ * anom + carry, truth=t, raw=curve(h, tgt)))
    _cache[(N, s_)] = R; return R


def per_gauge(R, key="pred"):
    per = {}
    for r in R: per.setdefault(r["station"], []).append(abs(r[key] - r["truth"]))
    return {k: float(np.median(v)) for k, v in per.items()}


H = lambda R, key="pred": float(np.median(list(per_gauge(R, key).values())))
snap = lambda x: (int(min(15, max(1, round(x[0])))), round(float(min(1, max(0, x[1]))) * 20) / 20)


def evaluate(x):
    N, s_ = snap(x); R = rows(N, s_); y = np.array([r["truth"] - r["pred"] for r in R])
    if PLANT: y = y + 0.03 * np.array([r["gt"] * np.cos(2 * np.pi * r["year"] / 18.61) for r in R])
    return {"score": H(R), "residual": y, "ctx": {k: np.array([r[k] for r in R]) for k in KEYS}, "N": N, "s": s_,
            "st": np.array([r["station"] for r in R])}


def compress(best):
    st = best["st"]; ids = sorted(set(st)); folds = [(i, np.where(st != i)[0], np.where(st == i)[0]) for i in ids]; grid = E.Grid(0.001, -8, 8)
    cab = B.compress_at_best(best["residual"], best["ctx"], FLOOD_SEALEVEL_FORECAST, grid, folds=folds, name="sea-level forecast")
    decoy = Term("random", "decoy", "noise", "decoy", (), lambda c: np.random.default_rng(0).normal(size=len(st)), physics=False)
    res = Q.analyse(FLOOD_SEALEVEL_FORECAST + [decoy], best["ctx"], best["residual"], grid, grammar=False, robust=True, groups=st,
                    folds=folds, null_N=19, bootstrap_B=0, name="sea-level forecast", blocks=[np.where(st == i)[0] for i in ids])
    gd = res["guards"]
    return dict(named=cab["named"], verdict=cab["verdict"], transfers=cab["transfers"], bits_saved_per_reading=cab["bits_saved_per_reading"],
                sd_before=cab["sd_before"], sd_after=cab["sd_after"], guards_winner=res["winner"]["terms"], coef=res["winner"]["coef"],
                null_p=gd.get("null_bits_saved", {}).get("p"), guards_verdict=Q.verdict(res))


names = {s["id"]: s["name"] for s in S}; built = rows(5, 0.0)
if PIN:   # a fixed setting on another set (the TEST look): no tuning, no compressor
    N, s_ = snap(PIN); R = rows(N, s_)
    print(json.dumps(dict(source=Path(SRC).name, pin=dict(N=N, s=s_), n=len(R), gauges=len(names), H_pin=H(R), H_built=H(built), H_raw=H(built, "raw"),
                          per_gauge={names[k]: dict(pin=v, built=per_gauge(built)[k], raw=per_gauge(built, "raw")[k]) for k, v in per_gauge(R).items()},
                          fitted=[dict(station=r["station"], origin=r["origin"], miss=r["pred"] - r["truth"], built=b["pred"] - b["truth"]) for r, b in zip(R, rows(N, 0.0) if N == 5 else R)]), indent=1, default=float))
    sys.exit()
t = B.tune(evaluate, [[1, 15], [0, 1]], budget=16, seed=0, start=[([5.0, 0.0], evaluate([5.0, 0.0]))])
SS = [round(0.1 * k, 1) for k in range(11)]; grid = {(N, s_): per_gauge(rows(N, s_)) for N in range(1, 16) for s_ in SS}
ids = sorted(names); Hg = {k: float(np.median([v[i] for i in ids])) for k, v in grid.items()}; gbest = min(Hg, key=Hg.get)
logo = {}
for i in ids:
    pick = min(grid, key=lambda k: np.median([grid[k][j] for j in ids if j != i])); logo[i] = dict(pick=pick, miss=grid[pick][i], built=grid[(5, 0.0)][i])
logoH = float(np.median([v["miss"] for v in logo.values()])); Hb = H(built)
adopt = logoH <= Hb - 0.003
bo_best = (t["best"]["N"], t["best"]["s"]); pin = (5, 0.0) if not adopt else (bo_best if t["best"]["score"] <= Hg[gbest] else gbest)
out = dict(planted=PLANT, n=len(built), gauges=len(ids), H_built=Hb, H_raw=H(built, "raw"),
           bo=dict(history=[dict(N=h["N"], s=h["s"], score=h["score"]) for h in t["history"]], best=dict(N=bo_best[0], s=bo_best[1], score=t["best"]["score"]), on_bound=t["on_bound"]),
           grid=dict(best=dict(N=gbest[0], s=gbest[1], score=Hg[gbest]), table={f"{N}": [Hg[(N, s_)] for s_ in SS] for N in range(1, 16)}, s=SS),
           logo=dict(H=logoH, gain=Hb - logoH, adopt=bool(adopt), per_gauge={names[i]: dict(N=v["pick"][0], s=v["pick"][1], miss=v["miss"], built=v["built"]) for i, v in logo.items()}),
           pin=dict(N=pin[0], s=pin[1], score=Hg.get(pin, H(rows(*pin)))), per_gauge_pin={names[k]: v for k, v in per_gauge(rows(*pin)).items()},
           per_gauge_built={names[k]: v for k, v in per_gauge(built).items()}, per_gauge_raw={names[k]: v for k, v in per_gauge(built, "raw").items()},
           compressor=compress(evaluate(list(pin))), compressor_built=compress(evaluate([5.0, 0.0])),
           fitted=[dict(station=r["station"], origin=r["origin"], miss=r["pred"] - r["truth"]) for r in rows(*pin)])
print(json.dumps(out, indent=1, default=float))

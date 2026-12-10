"""Protocol 17: name the LBM's along-wind street error on AIJ Case C (step 6 R0) and Tominaga & Shirzadi 2021 (step 10).

python physics/street_fields.py [--seeds 10]
Reads results/physics/f3s6_R0_points.csv, t21_1H_points.csv, t21_3H_points.csv. Writes results/physics/street_fields.json.
"""
import argparse, json, sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "physics"))
from physlib import terms as T  # noqa: E402
from physlib.engine import Term  # noqa: E402
import lateral_fields as LF  # noqa: E402

PHYS = ROOT / "results" / "physics"
GEO = [
    Term("along", "wind", "δ · [along-wind street]", "the street that runs with the wind is over-channelled", ("along",), lambda c: c["along"]),
    Term("cross", "wind", "δ · [cross street]", "the streets across the wind are too sheltered", ("cross",), lambda c: c["cross"]),
    Term("inter", "wind", "δ · [intersection]", "the intersections are off", ("inter",), lambda c: c["inter"]),
    Term("fetch_b", "wind", "b · (x + 2.5) / b", "the miss changes with distance into the array", ("fetch_b",), lambda c: c["fetch_b"]),
    Term("wall", "wind", "b · distance to the nearest face", "the miss depends on the distance from a wall", ("wall",), lambda c: c["wall"]),
    Term("src", "wind", "δ · [T21 dataset]", "instrument / dataset offset (2D mean vector vs scalar speed)", ("src",), lambda c: c["src"]),
]
GEO_NAMES = [t.name for t in GEO if t.name != "src"]
U_REF = {"C": None, "T": 3.1}


def load(name):
    if name == "C":
        p = np.genfromtxt(PHYS / "f3s6_R0_points.csv", delimiter=",", names=True)
        x, y, obs, pred = p["x"] / 0.2, p["y"] / 0.2, p["vs_obs"], p["vs_pred"]
    else:
        p = np.genfromtxt(PHYS / f"t21_{name}_points.csv", delimiter=",", names=True)
        x, y, obs, pred = p["x"] / 0.1, p["y"] / 0.1, p["speed_obs"], p["speed_pred"]
    key = np.round(x, 3) * 1e3 + np.round(np.abs(y), 3)
    out = {"x": [], "y": [], "r": [], "pred": []}
    for k in np.unique(key):
        i = np.where(key == k)[0]
        out["x"].append(x[i[0]]); out["y"].append(abs(y[i[0]]))
        out["r"].append(np.log(pred[i] / obs[i]).mean()); out["pred"].append(pred[i].mean())
    return {k: np.array(v) for k, v in out.items()}


def geometry(x, y):
    ay, ax = np.abs(y), np.abs(x)
    in_al = (ay > 0.5) & (ay < 1.5); in_cr = (ax > 0.5) & (ax < 1.5)
    # distance to the nearest face of blocks centred at 0, +-2 (half width 0.5)
    d = np.full(len(x), np.inf)
    for bx in (-2, 0, 2):
        for by in (-2, 0, 2):
            dx = np.maximum(np.abs(x - bx) - 0.5, 0); dy = np.maximum(np.abs(y - by) - 0.5, 0)
            d = np.minimum(d, np.hypot(dx, dy))
    return {"along": (in_al & ~in_cr).astype(float), "cross": (in_cr & ~in_al).astype(float),
            "inter": (in_al & in_cr).astype(float), "fetch_b": x + 2.5, "wall": d}


def ctx_of(parts):
    x = np.concatenate([p["x"] for p in parts]); y = np.concatenate([p["y"] for p in parts])
    lp = np.concatenate([np.log(p["pred"] / np.median(p["pred"])) for p in parts])
    src = np.concatenate([np.full(len(p["x"]), float(i > 0)) for i, p in enumerate(parts)])
    c = geometry(x, y); c.update(lp=lp, src=src)
    return c, x, np.concatenate([p["r"] for p in parts]), src


def pays(res, boot, keys, need):
    inc = res["guards"].get("inclusion_by_input", {}); p = res["guards"].get("null_bits_saved", {}).get("p", 1.0)
    h = {f["fold"]: f["transfers"] for f in res["holdout"]}; ok = all(h.get(f) for f in need)
    return {k: {"inclusion": inc.get(k, 0), "bootstrap": boot.get(k, 0), "folds_ok": ok, "null_p": p,
                "pays": bool(inc.get(k, 0) >= 0.8 and boot.get(k, 0) >= 0.6 and ok and p <= 0.05)} for k in keys}


def run(label, parts, folds, need, seeds, seed0):
    c, x, r, src = ctx_of(parts); n = len(r); lib = T.WIND + GEO
    syn = []
    for s in range(seeds):
        w = LF.search(lib, c, np.random.default_rng(seed0 + s).normal(0, r.std(), n))["winner"]["terms"]
        syn.append([t for t in w if any(k in t for k in GEO_NAMES)])
    silent = sum(not f for f in syn)
    res = LF.search(lib, c, r, folds(x, src), full=True, name=label)
    boot = LF.boot_inputs(res, r); rule = pays(res, boot, GEO_NAMES, need)
    named = [k for k, v in rule.items() if v["pays"]]
    reading = "untrustworthy" if silent < 9 else ("named: " + ", ".join(named) if named else "not named")
    print(label, "n", n, "silent", silent, res["winner"]["terms"], reading, flush=True)
    return {"n": n, "synthetic_silent": silent, "search": LF._sum(res), "rule": rule, "reading": reading,
            "holdout": [(f["fold"], f["transfers"]) for f in res["holdout"]],
            "x": x.tolist(), "y": np.concatenate([p["y"] for p in parts]).tolist(), "r": r.tolist(), "mu": res["_mu"].tolist(), "src": src.tolist()}


def f_s1(x, src):
    return [("C -> T1", np.where(src == 0)[0], np.where(src == 1)[0]), ("T1 -> C", np.where(src == 1)[0], np.where(src == 0)[0]),
            ("upstream -> downstream", np.where(x < 0)[0], np.where(x >= 0)[0]), ("downstream -> upstream", np.where(x >= 0)[0], np.where(x < 0)[0])]


def f_s2(x, src):
    return f_s1(x, src)[2:]


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--seeds", type=int, default=10); a = ap.parse_args()
    C, T1, T3 = load("C"), load("1H"), load("3H")
    out = {"protocol": "physics/PROTOCOL-17.md",
           "S1": run("S1: C + T1", [C, T1], f_s1, ("C -> T1", "T1 -> C"), a.seeds, 1700),
           "S2": run("S2: T3", [T3], f_s2, ("upstream -> downstream", "downstream -> upstream"), a.seeds, 1710)}
    (PHYS / "street_fields.json").write_text(json.dumps(out, indent=1, default=float))


if __name__ == "__main__":
    main()

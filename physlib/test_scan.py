"""Planted tests for the Protocol 37 upgrades (physlib/scan.py). Pass rules are fixed in physics/PROTOCOL-37.md.
    python -m physlib.test_scan [U1 U3 ...] > results/physics/sweep37/planted.json
Each test prints KEEP or DROP with its two rates. Written fresh for SPARC / gridzip-lab."""
from __future__ import annotations
import json, sys, time
import numpy as np
from physlib import scan as S

NP, POW, FALSE = 199, 40, 200


def table(rng, G=12, m=20, kg=3, kr=3, icc=0.5):
    """Clustered noise: group offsets carry `icc` of the variance; kg inputs constant within a group, kr row-level."""
    c = np.repeat(np.arange(G), m); n = G * m
    y = np.sqrt(icc) * rng.normal(size=G)[c] + np.sqrt(1 - icc) * rng.normal(size=n)
    X = {f"g{j}": rng.normal(size=G)[c] for j in range(kg)}
    X.update({f"x{j}": rng.normal(size=n) + 0.5 * rng.normal(size=G)[c] for j in range(kr)})
    return y, X, c


def ar1(rng, n, rho):
    e = rng.normal(size=n); v = np.empty(n); v[0] = e[0]
    for i in range(1, n): v[i] = rho * v[i - 1] + np.sqrt(1 - rho * rho) * e[i]
    return v


def rate(fn, seeds): return float(np.mean([bool(fn(np.random.default_rng(1000 + s), s)) for s in range(seeds)]))


def u1():
    def run(rng, s, b):
        y, X, c = table(rng); y = y + b * X["g0"]
        r = S.screen(y, {"g0": X["g0"]}, c, n_perm=NP, seed=s)["signals"]["g0"]; return r["p_row"] < 0.05, r["p"] < 0.05
    false = np.mean([run(np.random.default_rng(1000 + s), s, 0.0) for s in range(FALSE)], axis=0)
    grid = [0.15, 0.25, 0.4, 0.6, 0.8, 1.0, 1.3]; tab = []
    for b in grid:
        pw = np.mean([run(np.random.default_rng(5000 + s), s, b) for s in range(POW)], axis=0); tab.append([b, float(pw[0]), float(pw[1])])
    b_row = next((t for t in tab if t[1] >= 0.8), tab[-1]); b_two = next((t for t in tab if t[2] >= 0.8), None)
    return {"false_row": float(false[0]), "false_two_level": float(false[1]), "power_table_b_row_two": tab,
            "power_two_level_at_row_strength": b_row[2], "strength_row_80": b_row[0], "strength_two_level_80": b_two[0] if b_two else None,
            "keep": bool(false[1] <= 0.10 and false[0] > 0.30 and b_row[2] >= 0.80)}


def u1b():
    G, m = 6, 200; c = np.repeat(np.arange(G), m); t = np.tile(np.arange(m), G)
    def run(rng, s, b):
        x = np.concatenate([ar1(rng, m, 0.8) for _ in range(G)]); y = np.concatenate([ar1(rng, m, 0.8) for _ in range(G)]) + b * x
        a = S.screen(y, {"x": x}, c, n_perm=NP, seed=s)["signals"]["x"]["p_within"]
        r = S.screen(y, {"x": x}, c, n_perm=NP, seed=s, order=t, shift=True)["signals"]["x"]["p_within"]; return a < 0.05, r < 0.05
    false = np.mean([run(np.random.default_rng(1000 + s), s, 0.0) for s in range(FALSE)], axis=0)
    tab = [[b] + list(map(float, np.mean([run(np.random.default_rng(5000 + s), s, b) for s in range(POW)], axis=0))) for b in (0.1, 0.2, 0.3, 0.45)]
    at = next((t_ for t_ in tab if t_[1] >= 0.8), tab[-1])
    return {"false_shuffle": float(false[0]), "false_rotate": float(false[1]), "power_table_b_shuffle_rotate": tab,
            "keep": bool(false[1] <= 0.10 and false[0] > 0.30 and at[2] >= 0.60)}


def u2():
    def run(rng, s, b):
        n = 200; X = {f"x{j}": rng.normal(size=n) for j in range(20)}; y = rng.normal(size=n) + b * X["x0"]
        sg = S.screen(y, X, None, n_perm=NP, seed=s)["signals"]
        return sg["x0"]["fam_p"] < 0.05, any(v["fam_p"] < 0.05 for k, v in sg.items() if k != "x0" or b == 0), any(v["q"] < 0.05 for v in sg.values())
    pw = np.mean([run(np.random.default_rng(5000 + s), s, 0.35) for s in range(POW)], axis=0)
    fl = np.mean([run(np.random.default_rng(1000 + s), s, 0.0) for s in range(FALSE)], axis=0)
    return {"power_family": float(pw[0]), "false_family_any": float(fl[1]), "false_q_any": float(fl[2]), "keep": bool(pw[0] >= 0.8 and fl[1] <= 0.10)}


def u3():
    def run(rng, s, kind):
        y, X, c = table(rng, G=10, m=30, kg=0, kr=5, icc=0.3); z = lambda v: (v - v.mean()) / v.std()
        y = y + 0.4 * z(X["x0"]) + 0.3 * z(X["x1"])
        if kind == "product": y = y + 0.45 * z(X["x0"]) * z(X["x1"])
        if kind == "gate": y = y + 0.7 * z(X["x0"]) * (X["x1"] > np.median(X["x1"]))
        f = S.interactions(y, X, c, n_perm=NP, seed=s)["found"]
        if kind in ("product", "gate"): return f is not None and all(k in f["term"] for k in ("x0", "x1"))
        return f is not None
    out = {"power_product": rate(lambda r, s: run(r, s, "product"), POW), "power_gate": rate(lambda r, s: run(r, s, "gate"), POW),
           "false_main_only": rate(lambda r, s: run(r, s, "main"), FALSE)}
    def noise(rng, s):
        y, X, c = table(rng, G=10, m=30, kg=2, kr=4, icc=0.5); return S.interactions(y, X, c, n_perm=NP, seed=s)["found"] is not None
    out["false_noise"] = rate(noise, FALSE)
    out["keep"] = bool(min(out["power_product"], out["power_gate"]) >= 0.7 and max(out["false_main_only"], out["false_noise"]) <= 0.10); return out


def u4():
    def spatial(rng, s, b):
        n = 300; xy = rng.uniform(0, 1, (n, 2)); f = np.sin(5 * xy[:, 0] + rng.uniform(0, 6)) * np.cos(4 * xy[:, 1] + rng.uniform(0, 6))
        return S.structure(rng.normal(size=n) + b * f / f.std(), coords=xy, n_perm=NP, seed=s)["neighbour"]["p"] < 0.05
    def serial(rng, s, rho):
        G, m = 5, 60; c = np.repeat(np.arange(G), m); t = np.tile(np.arange(m), G)
        e = np.concatenate([ar1(rng, m, rho) for _ in range(G)]) + rng.normal(size=G)[c]
        return S.structure(e, time=t, groups=c, n_perm=NP, seed=s)["lag"]["p"] < 0.05
    def noise(rng, s):
        G, m = 5, 60; c = np.repeat(np.arange(G), m); n = G * m; e = rng.normal(size=n)
        r = S.structure(e, coords=rng.uniform(0, 1, (n, 2)), time=np.tile(np.arange(m), G), groups=c, n_perm=NP, seed=s)
        return r["neighbour"]["p"] < 0.05, r["lag"]["p"] < 0.05, r["group_share"]["p"] < 0.05
    fl = np.mean([noise(np.random.default_rng(1000 + s), s) for s in range(FALSE)], axis=0)
    out = {"power_spatial": rate(lambda r, s: spatial(r, s, 0.6), POW), "power_lag": rate(lambda r, s: serial(r, s, 0.4), POW),
           "false_neighbour": float(fl[0]), "false_lag": float(fl[1]), "false_group": float(fl[2])}
    out["keep"] = bool(min(out["power_spatial"], out["power_lag"]) >= 0.8 and max(fl) <= 0.10); return out


def u5():
    def run(rng, s, law):
        n, G = 300, 10; c = np.repeat(np.arange(G), n // G); X = {f"x{j}": rng.lognormal(0, 0.5, n) for j in range(8)}
        y = rng.normal(size=n) + 0.5 * rng.normal(size=G)[c]; z = lambda v: (v - v.mean()) / v.std()
        if law == "ratio": y = y + 0.7 * z(X["x0"] / X["x1"])
        if law == "power": y = y + 0.7 * z(X["x2"] ** 2)
        if law == "step": y = y + 1.3 * (X["x3"] > np.median(X["x3"]))
        f = S.symbolic(y, X, c, n_perm=NP // 2, seed=s)["found"]
        if law == "ratio": return f is not None and f["form"] == "ratio" and f["inputs"] == ["x0", "x1"]
        if law == "power": return f is not None and f["inputs"] == ["x2"] and f["form"] in ("x^2", "x")
        if law == "step": return f is not None and f["inputs"] == ["x3"] and f["form"] == "step"
        return f is not None
    out = {f"power_{k}": rate(lambda r, s, k=k: run(r, s, k), POW) for k in ("ratio", "power", "step")}
    out["false_noise"] = rate(lambda r, s: run(r, s, "none"), FALSE)
    out["keep"] = bool(min(out["power_ratio"], out["power_power"], out["power_step"]) >= 0.7 and out["false_noise"] <= 0.10); return out


def u6():
    def run(rng, s, b):
        n, G = 1000, 10; c = np.repeat(np.arange(G), n // G); X = {f"x{j}": rng.normal(size=n) for j in range(5)}
        y = rng.normal(size=n) + 0.3 * rng.normal(size=G)[c] + b * np.sin(3 * X["x0"]); r = S.ceiling(y, X, c, seed=s)
        return r["gap"] >= 0.05, r["trees_oof_r2"] > 0.05
    pw = np.mean([run(np.random.default_rng(5000 + s), s, 0.7) for s in range(POW)], axis=0)
    fl = np.mean([run(np.random.default_rng(1000 + s), s, 0.0) for s in range(60)], axis=0)
    return {"power_gap": float(pw[0]), "false_ceiling": float(fl[1]), "false_seeds": 60, "keep": bool(pw[0] >= 0.8 and fl[1] <= 0.10)}


def u7():
    def run(rng, s, r):
        zs, single = {}, []
        for t in range(3):
            n = 60; x = rng.normal(size=n); y = r * x + np.sqrt(1 - r * r) * rng.normal(size=n)
            z = S.role_z(y, x, None, n_perm=NP, seed=s + t); zs[f"t{t}"] = z["z"]; single.append(z["p"] < 0.05)
        return S.shared(zs)["p"] < 0.05, np.mean(single)
    pw = np.mean([run(np.random.default_rng(5000 + s), s, 0.23) for s in range(POW)], axis=0)
    fl = np.mean([run(np.random.default_rng(1000 + s), s, 0.0) for s in range(FALSE)], axis=0)
    return {"power_pooled": float(pw[0]), "power_single_table": float(pw[1]), "false_pooled": float(fl[0]),
            "keep": bool(pw[0] >= 0.8 and pw[1] < 0.5 and fl[0] <= 0.10)}


TESTS = {"U1": u1, "U1b": u1b, "U2": u2, "U3": u3, "U4": u4, "U5": u5, "U6": u6, "U7": u7}

if __name__ == "__main__":
    out = {}
    for k in (sys.argv[1:] or TESTS):
        t0 = time.time(); out[k] = TESTS[k](); out[k]["seconds"] = round(time.time() - t0, 1)
        print(k, "KEEP" if out[k]["keep"] else "DROP", json.dumps({a: b for a, b in out[k].items() if a != "keep"}), file=sys.stderr, flush=True)
    print(json.dumps(out, indent=1))

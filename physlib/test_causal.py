"""Planted tests for physlib.causal under physics/PROTOCOL-38C.md. `python -m physlib.test_causal V1 V2 ...`
Results: results/physics/sweep38/planted_<V>.json. Seeds and designs are fixed here, before scoring."""
import json, sys, pathlib, multiprocessing as mp
import numpy as np
from scipy.stats import spearmanr
from physlib import causal as C, scan
from physlib.test_scan import table, ar1

OUT = pathlib.Path(__file__).resolve().parent.parent / "results" / "physics" / "sweep38"


def grouped(rng, G=20, m=8):
    c = np.repeat(np.arange(G), m); n = G * m
    return c, n, (lambda: rng.normal(size=G)[c]), (lambda: rng.normal(size=n))


def v1(s):
    rng = np.random.default_rng(3800 + s); c, n, g, r = grouped(rng); x = g() + r(); y = 0.8 * x + 0.7 * g() + 0.7 * r()
    real = C._typ(y) - C._typ(y - 0.8 * (x - x.mean())); f = C.gain_forecast(y, x, c, n_boot=300, seed=s)
    return [f["lo"] <= real <= f["hi"], f["hi"] - f["lo"], real]


def v2(s, kind):
    rng = np.random.default_rng(13900 + s)
    if kind == "noise_a": y, X, c = table(rng, kg=6, kr=0); return max(C.bma(y, X, c)["pip"].values()) >= 0.5
    if kind == "noise_b": y, X, c = table(rng); return max(C.bma(y, X, c)["pip"].values()) >= 0.5
    if kind == "power": y, X, c = table(rng, kg=6, kr=0); y = y + 1.0 * X["g0"]; return C.bma(y, X, c)["pip"]["g0"] >= 0.5
    if kind == "twin":
        y, X, c = table(rng); X["twin"] = X["x0"] + np.sqrt(1 / 0.95 ** 2 - 1) * X["x0"].std() * rng.normal(size=len(y)); y = y + 0.6 * X["x0"]
        p = C.bma(y, X, c)["pip"]; return p["x0"] + p["twin"] >= 0.8
    if kind == "serial":
        c = np.repeat(np.arange(6), 100); y = np.concatenate([ar1(rng, 100, 0.7) for _ in range(6)])
        X = {f"a{j}": np.concatenate([ar1(rng, 100, 0.7) for _ in range(6)]) for j in range(6)}
        return max(C.bma(y, X, c, order=np.arange(600))["pip"].values()) >= 0.5


def v3(s, kind):
    rng = np.random.default_rng(4000 + s)
    if kind == "conf":
        c, n, g, r = grouped(rng, 30, 8); Z = g() + r(); X = Z + r(); y = 0.6 * Z + 0.7 * g() + r()
        d = C.graph(y, dict(Z=Z, X=X, n1=g(), n2=g(), n3=r(), n4=r()), c, seed=s)["inputs"]; return [d["Z"]["direct"], d["X"]["direct"]]
    if kind == "noise": y, X, c = table(rng); return len(C.graph(y, X, c, seed=s)["direct"]) > 0
    if kind == "leak":
        n = 300; obs = rng.normal(size=n) * 2 + 5; pred = obs + 0.5 * rng.normal(size=n); y = pred - obs
        X = dict(leak_obs=np.sign(obs) * obs ** 2 * (1 + 0.03 * rng.normal(size=n)), leak_err=2 * y + 1 + 0.05 * rng.normal(size=n),
                 clean=0.6 * (obs - 5) / 2 + 0.8 * rng.normal(size=n), model_out=pred)
        L = C.leak_check(X, y, pred); return [L["leak_obs"]["leak"], L["leak_err"]["leak"], L["clean"]["leak"], L["model_out"]["leak"]]


def v4(s, kind):
    rng = np.random.default_rng(14100 + s); y, X, c = table(rng, G=20, m=15, kg=3, kr=5)
    if kind == "step": y = y + 1.2 * (X["x2"] > 0.5); return C.importance(y, X, c, seed=s)["top"] == "x2"
    return max(C.importance(y, X, c, seed=s)["importance"].values()) > 0.02


def v5(s, slope):
    rng = np.random.default_rng(14200 + s); c, n, g, r = grouped(rng, 20, 15); t = g() + r(); obs = t + 0.5 * r(); pred = slope * t + 0.3 * g() + 0.4 * r()
    y = pred - obs; k = C.contrast(y, pred, 0.5, c, n_boot=300, seed=s)
    ba = spearmanr(y, (pred + obs) / 2).pvalue < 0.05; return [k["call"] != "none", k["call"] == "flat", ba]


def v6(G):
    rng = np.random.default_rng(4300 + G); target = C.mde(G * 5, G, levels=2)["between"]; a = 0.05 / 2

    def power(rho, N=1500):
        hit = 0
        for _ in range(N):
            x = rng.normal(size=G); y = rho * x + np.sqrt(1 - rho ** 2) * rng.normal(size=G); hit += spearmanr(x, y).pvalue <= a
        return hit / N
    lo, hi = 0.0, 0.999
    for _ in range(12):
        mid = (lo + hi) / 2
        if power(mid) < 0.8: lo = mid
        else: hi = mid
    sim = (lo + hi) / 2; sim_s = float(6 / np.pi * np.arcsin(sim / 2))       # Pearson -> Spearman for normal data
    return dict(G=G, formula=target, simulated=sim_s, ok=bool(abs(target - sim_s) <= 0.05))


def v4b(s, kind, base=40000):
    """A6: 20 groups x 15 rows, 3 group-level + 5 row-level inputs. kinds: step/u/noise on a row input, g* on a group input."""
    rng = np.random.default_rng(base + s + {"step": 0, "u": 1000, "noise": 2000, "gstep": 3000, "gu": 4000}[kind]); y, X, c = table(rng, G=20, m=15, kg=3, kr=5)
    a = "g1" if kind[0] == "g" else "x2"; x = X[a]
    if kind.endswith("step"): y = y + 1.2 * (x > 0.5)
    elif kind.endswith("u"): y = y + 0.8 * (x ** 2 - 1)
    r = C.shape_screen(y, X, c, seed=s)["inputs"]; top = next(iter(r)); hit = top == a and r[a]["fam_p"] <= 0.05
    lin = scan.screen(y, X, c, n_perm=199, seed=s)["signals"]; lt = min(lin, key=lambda q: lin[q]["fam_p"])
    return [hit, min(v["fam_p"] for v in r.values()) <= 0.05, lt == a and lin[a]["fam_p"] <= 0.05]


def v8(s, kind, base=60000, pgs=(16, 9, 36)):
    """A7: 4 groups x (40 x 40) grid; error and 5 inputs are independent smooth fields (sigma 3 cells)."""
    from scipy.ndimage import gaussian_filter
    rng = np.random.default_rng(base + s + {"noise": 0, "power": 1000, "step": 2000}[kind]); G, L = 4, 40
    def field():
        f = np.stack([gaussian_filter(rng.normal(size=(L, L)), 3, mode="wrap") for _ in range(G)]); return (f / f.std()).ravel()
    c = np.repeat(np.arange(G), L * L); rr, cc = np.divmod(np.tile(np.arange(L * L), G), L); xy = np.column_stack([cc, rr])
    y = field() + 0.7 * rng.normal(size=G)[c]; X = {f"x{j}": field() for j in range(5)}
    if kind == "power": y = y + 0.5 * X["x0"]
    if kind == "step": y = y + 1.0 * (X["x0"] > 0.5)
    fam = lambda r: min(v["fam_p"] for v in r.values()); first = lambda r: min(r, key=lambda q: r[q]["fam_p"]) == "x0" and r["x0"]["fam_p"] <= 0.05
    row = scan.screen(y, X, c, n_perm=199, seed=s)["signals"]; out = [fam(row) <= 0.05]
    for pg in pgs:
        yt, Xt, gt, od, _ = C.blocked(y, X, c, xy, per_group=pg); a = scan.screen(yt, Xt, gt, n_perm=199, seed=s, order=od, shift=True)["signals"]; b = C.shape_screen(yt, Xt, gt, seed=s, order=od, shift=True)["inputs"]
        out += [fam(a) <= 0.05, fam(b) <= 0.05, first(a), next(iter(b)) == "x0" and b["x0"]["fam_p"] <= 0.05]
    return out


def v7(s, b):
    rng = np.random.default_rng(4400 + s); n = 10; X = {f"x{j}": rng.normal(size=n) for j in range(5)}
    before = 1.0 + 0.2 * rng.normal(size=n); after = before - (b * X["x0"] + 0.1 * rng.normal(size=n))
    return C.delta_screen(before, after, X, n_perm=1999, seed=s)["fam_p"] <= 0.05


def run(name):
    with mp.Pool(4) as P:
        M = lambda f, args: np.array(P.starmap(f, args), float)
        if name == "V1":
            r = M(v1, [(s,) for s in range(60)]); o = dict(coverage=r[:, 0].mean(), mean_width=r[:, 1].mean(), mean_real=r[:, 2].mean()); o["keep"] = o["coverage"] >= 0.70
        elif name == "V2":
            fa = np.r_[M(v2, [(s, "noise_a") for s in range(100)]), M(v2, [(s, "noise_b") for s in range(100)])].mean()
            o = dict(false=fa, power=M(v2, [(s, "power") for s in range(40)]).mean(), twin=M(v2, [(s, "twin") for s in range(40)]).mean(),
                     false_serial=M(v2, [(s, "serial") for s in range(100)]).mean())
            o["keep"] = o["false"] <= 0.10 and o["power"] >= 0.70 and o["twin"] >= 0.80; o["keep_serial"] = o["false_serial"] <= 0.10
        elif name == "V3":
            cf = M(v3, [(s, "conf") for s in range(40)]).mean(0); lk = M(v3, [(s, "leak") for s in range(100)]).mean(0)
            o = dict(Z_direct=cf[0], X_direct=cf[1], false_direct=M(v3, [(s, "noise") for s in range(200)]).mean(), leak_obs=lk[0], leak_err=lk[1], clean_flagged=lk[2], model_out_flagged=lk[3])
            o["keep_graph"] = o["Z_direct"] >= 0.8 and o["X_direct"] <= 0.2 and o["false_direct"] <= 0.10
            o["keep_leak"] = min(o["leak_obs"], o["leak_err"]) >= 0.95 and o["clean_flagged"] <= 0.05
        elif name == "V4":
            o = dict(top_right=M(v4, [(s, "step") for s in range(40)]).mean(), false=M(v4, [(s, "noise") for s in range(100)]).mean()); o["keep"] = o["top_right"] >= 0.9 and o["false"] <= 0.10
        elif name.startswith("V4b"):
            base = 50000 if name.endswith("2") else 40000; R = lambda kd, k: M(v4b, [(s, kd, base) for s in range(k)]).mean(0)
            st, u, nz, gs, gu = R("step", 40), R("u", 40), R("noise", 100), R("gstep", 40), R("gu", 40)
            o = dict(step=st[0], u=u[0], false=nz[1], group_step=gs[0], group_u=gu[0], linear_screen_on_u=u[2], linear_screen_on_step=st[2])
            o["keep"] = o["step"] >= 0.9 and o["u"] >= 0.8 and o["false"] <= 0.10
        elif name.startswith("V8"):
            base, pgs = (80000, (36, 16, 64)) if name == "V8b" else (70000 if name.endswith("2") else 60000, (16, 9, 36)); nz = M(v8, [(s, "noise", base, pgs) for s in range(100)]).mean(0); pw = M(v8, [(s, "power", base, pgs) for s in range(40)]).mean(0); st = M(v8, [(s, "step", base, pgs) for s in range(40)]).mean(0)
            o = dict(tiles=list(pgs), false_rows=nz[0], false_tiles=nz[1], false_tiles_shape=nz[2], power_tiles=pw[3], step_found_shape=st[4],
                     second=dict(false=nz[5], false_shape=nz[6], power=pw[7]), third=dict(false=nz[9], false_shape=nz[10], power=pw[11]))
            o["keep"] = o["false_rows"] > 0.30 and o["false_tiles"] <= 0.10 and o["false_tiles_shape"] <= 0.10 and o["power_tiles"] >= 0.70
        elif name == "V5":
            a = M(v5, [(s, 1.0) for s in range(200)]).mean(0); b = M(v5, [(s, 0.7) for s in range(40)]).mean(0)
            o = dict(false=a[0], old_bland_altman_false=a[2], power=b[1]); o["keep"] = o["false"] <= 0.10 and o["power"] >= 0.80
        elif name == "V6":
            rows = [v6(G) for G in (8, 23, 80)]; o = dict(rows=rows, keep=all(r["ok"] for r in rows))
        elif name == "V7":
            o = dict(power=M(v7, [(s, 0.3) for s in range(40)]).mean(), false=M(v7, [(s, 0.0) for s in range(200)]).mean()); o["keep"] = o["power"] >= 0.6 and o["false"] <= 0.10
    o = json.loads(json.dumps(o, default=lambda v: bool(v) if isinstance(v, (bool, np.bool_)) else float(v)))
    OUT.mkdir(parents=True, exist_ok=True); (OUT / f"planted_{name}.json").write_text(json.dumps(o, indent=1)); print(name, json.dumps(o))


if __name__ == "__main__":
    for a in sys.argv[1:] or ["V1", "V2", "V3", "V4", "V5", "V6", "V7"]: run(a)

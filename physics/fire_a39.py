"""PROTOCOL-FIRE amendment A39: which houses burn, with house spacing (SSD) and the model's neighbour loss, seven fires.

python physics/fire_a39.py <name>=<a39 table.npz> [...] --out <search.json> [--thin=5] [--stage checks|search|all]

Tables come from FireSim scripts/a39_tables.py (population B, one row per building, no coordinates). y = destroyed.
Library: the five A35 house terms (building_density, house_canopy, house_flame, house_embers, wildland_edge) and the
three house terms of physlib/fire_research.py (ssd, ssd_close, house_neighbours_lost from the model). year_built is
left out (no open year built). The observed neighbours-lost column is reported as a diagnostic only, never searched.

Two passes. Offset: the engine codes y - p_M5 (what M5 misses). No offset: y - the fire's own rate. In both, each
fire's mean is taken out (its level) and every 5th building is kept (--thin=5) for the MDL search
(physlib.guards.analyse, grammar off, plain Gaussian code (robust off: with binary y most residuals are exactly 0
and the robust sd collapses; found by the planted check of a test run on the four
calibration fires; that run's noise twin, which uses real y, was seen; no real search result was read), leave-one-fire-out folds, 3 km
blocks). The engine codes Gaussian residuals; signs,
sizes and held-out bits come from a logistic refit on every building: logit P = offset + c_fire + b . terms (offset =
M5 log-odds clipped at 1e-4 in the offset pass, 0 in the other), probabilities clipped to [0.005, 0.995] for bits as
results/a38/SCORING.md.
Named pooled (A35's rule): in the pooled winner, picked in >= 50 % of 30 block-bootstrap re-searches (counted by term),
saving more bits than every one of 19 block-shuffled nulls, with the planted check and the noise twin passed.
Lead (A39): named pooled, the single-term logistic coefficient has the pooled sign on >= 6 of 7 fires alone, and the
term lowers held-out bits per building on >= 5 of 7 leave-one-fire-out folds (fit on six fires, c_test = mean of the
six constants, compared with the same fit without the term).
Spacing-only model: no offset, fire constants + the no-offset pass's named terms, fitted on six fires and scored on the
seventh (c_test = mean of the six constants), against B0, B1 (2021+ fires), B2 and M5 on that fire. B0-B2 were fitted on
the four calibration fires (results/a38/baseline_fits.json), so they are in-sample there.
Planted check: y drawn from M5 on every fire, and on one fire from logit = M5 offset - 0.8 ln(SSD / 10 m) (centred);
the fire is the one with the largest sum of p(1 - p) under M5 (fixed before drawing). Pass: the pooled search names
ssd, negative, and the logistic refit on that fire is within 30 % of -0.8. Noise twin: ssd_m shuffled within each fire,
real y; pass if ssd is not in the pooled winner (both passes). Written fresh.
"""
import json, sys, time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "physics"))
from physlib import engine as E, guards as Q, terms as T                 # noqa: E402
from physlib.fire_research import FIRE_RESEARCH                          # noqa: E402
from physlib.guards import _resample                                     # noqa: E402
from fire_real import block_shuffle                                      # noqa: E402

G = E.Grid(0.05, -2.0, 2.0)
ROBUST = False   # binary outcomes: the robust (MAD) sd collapses where most residuals are exactly 0 (p ~ 0, y = 0); plain Gaussian code
HOUSE = ["building_density", "house_canopy", "house_flame", "house_embers", "wildland_edge"]
NEW = ["ssd", "ssd_close", "house_neighbours_lost"]
MODEL_TERMS = {"house_flame", "house_embers", "house_neighbours_lost"}   # computed from the fire model's run
TERMS = [t for t in T.FIRE if t.name in HOUSE] + [t for t in FIRE_RESEARCH if t.name in NEW]
assert sorted(t.name for t in TERMS) == sorted(HOUSE + NEW)
B0 = 0.2843310498414466
CLIP = (0.005, 0.995)
lg = lambda z: 1.0 / (1.0 + np.exp(-z))


def bits(y, p):
    p = np.clip(p, *CLIP); return float(-np.mean(y * np.log2(p) + (1 - y) * np.log2(1 - p)))


def load(path):
    d = np.load(path, allow_pickle=False); m = json.loads(str(d["meta"]))
    c = dict(bld100=d["bld100"].astype(float), cc30=d["cc30"].astype(float),
             lnflame=np.log(np.maximum(np.nan_to_num(d["flame"].astype(float), nan=0.0), 0.1)),
             lnember=np.log1p(np.nan_to_num(d["embers"].astype(float), nan=0.0)), lnwild=np.log(30.0 + d["wild_d"].astype(float)),
             ssd_m=d["ssd_m"].astype(float), nbr_lost=d["nbr_lost"].astype(float))
    return dict(ctx=c, y=d["y"].astype(float), p=d["p"].astype(float), off=d["offset"].astype(float), b1=d["b1"].astype(float),
                b2=d["b2"].astype(float), blk3=d["blk3"].astype(np.int64), obs=d["nbr_lost_obs"].astype(float), popA=d["popA"].astype(bool),
                joined=d["joined"].astype(bool), meta=m)


def column(name, ctx):
    """The term's column as the engine builds it (centred on the rows given)."""
    t = next(t for t in TERMS if t.name == name); v = np.asarray(t.build(ctx), float).reshape(len(next(iter(ctx.values()))), -1)[:, 0]
    return v - v.mean()


# ------------------------------------------------------------------------------------------------ logistic refits
def logit_fit(X, y, off, ridge=1e-6, it=100):
    """Newton IRLS with step halving (the penalised log-likelihood must not fall); X carries its own constant columns."""
    def ll(b):
        eta = off + X @ b; return float(np.sum(y * eta - np.logaddexp(0.0, eta)) - 0.5 * ridge * b @ b)
    b = np.zeros(X.shape[1]); cur = ll(b)
    for _ in range(it):
        eta = off + X @ b; p = lg(eta); w = np.maximum(p * (1 - p), 1e-9)
        H = X.T @ (X * w[:, None]) + ridge * np.eye(X.shape[1]); gr = X.T @ (y - p) - ridge * b
        st = np.linalg.solve(H, gr); t = 1.0
        while t > 1e-6:
            new = ll(b + t * st)
            if new >= cur - 1e-12: break
            t *= 0.5
        b = b + t * st; done = abs(new - cur) < 1e-9 * (1 + abs(cur)); cur = new
        if done or np.max(np.abs(t * st)) < 1e-8: break
    return b


def design(F, idx, terms, stats=None):
    """Fire dummies for the fires in idx and the terms' columns (pooled-standardised with stats from training)."""
    cols = []
    for t in terms:
        cols.append(np.concatenate([F[i]["col"][t] for i in idx]))
    Z = np.column_stack(cols) if cols else np.zeros((sum(len(F[i]["y"]) for i in idx), 0))
    if stats is None:
        stats = (Z.mean(0), Z.std(0) + 1e-12) if cols else (np.zeros(0), np.ones(0))
    Z = (Z - stats[0]) / stats[1]
    return Z, stats


def pooled_fit(F, train, terms, use_off):
    Z, st = design(F, train, terms)
    D = np.zeros((len(Z), len(train))); s = 0
    for k, i in enumerate(train):
        n = len(F[i]["y"]); D[s:s + n, k] = 1; s += n
    y = np.concatenate([F[i]["y"] for i in train]); off = np.concatenate([F[i]["off"] if use_off else np.zeros(len(F[i]["y"])) for i in train])
    b = logit_fit(np.hstack([D, Z]), y, off)
    return b[:len(train)], b[len(train):], st


def predict(F, i, const, beta, st, terms, use_off):
    Z, _ = design(F, [i], terms, st)
    return lg((F[i]["off"] if use_off else 0.0) + const + (Z @ beta if len(terms) else 0.0))


def lofo_bits(F, terms, use_off):
    """Held-out bits per building on each fire: fit on the other six, c_test = mean of their constants."""
    out = []
    for i in range(len(F)):
        tr = [j for j in range(len(F)) if j != i]
        c, b, st = pooled_fit(F, tr, terms, use_off)
        out.append(bits(F[i]["y"], predict(F, i, float(np.mean(c)), b, st, terms, use_off)))
    return out


def per_fire_sign(F, i, t, use_off):
    x = F[i]["col"][t]; s = x.std()
    if s < 1e-12: return 0.0
    X = np.column_stack([np.ones(len(x)), (x - x.mean()) / s])
    return float(logit_fit(X, F[i]["y"], F[i]["off"] if use_off else np.zeros(len(x)))[1] / s)


# ------------------------------------------------------------------------------------------------ the MDL search
def residual_table(F, use_off, thin, yfield="y"):
    ctx, y, fid, blk, level = {}, [], [], [], {}
    for i, f in enumerate(F):
        r = np.arange(0, len(f["y"]), thin)
        res = f[yfield][r] - (f["p"][r] if use_off else f[yfield].mean())
        level[f["name"]] = float(res.mean()); y.append(res - res.mean()); fid.append(np.full(len(r), i)); blk.append(f["blk3"][r] + 10 ** 7 * i)
        for k, v in f["ctx"].items():
            ctx.setdefault(k, []).append(v[r])
    return {k: np.concatenate(v) for k, v in ctx.items()}, np.concatenate(y), np.concatenate(fid), np.concatenate(blk), level


def boot_terms(built, y, blk, B=30, seed=0):
    rng = np.random.default_rng(seed); L = E.library_info(built); sel = {}
    for _ in range(B):
        rows = _resample(rng, len(y), blk)
        w, _, _ = E.search(built, y, G, library_size=L, rows=rows, robust=ROBUST)
        for t in w["terms"]: sel[t] = sel.get(t, 0) + 1
    return {k: v / B for k, v in sorted(sel.items(), key=lambda kv: -kv[1])}


def null_bits(built, y, blk, N=19, seed=1):
    rng = np.random.default_rng(seed); L = E.library_info(built); out = []
    for _ in range(N):
        yp = block_shuffle(y, blk, rng)
        w, ranked, _ = E.search(built, yp, G, library_size=L, robust=ROBUST)
        none = next((r for r in ranked if not r["terms"]), None) or E.exact_bits([], yp, G, L, robust=ROBUST)
        out.append((none["total_bits"] - w["total_bits"]) / len(y))
    return out


def pooled_search(F, use_off, thin, names, boot=True):
    ctx, y, fid, blk, level = residual_table(F, use_off, thin)
    folds = [(f"fit the others, test {names[i]}", np.where(fid != i)[0], np.where(fid == i)[0]) for i in range(len(names))]
    res = Q.analyse(TERMS, ctx, y, G, grammar=False, robust=ROBUST, folds=folds, groups=blk, bootstrap_B=0, null_N=0, name="A39", blocks=None, neighbour=False)
    built = res["_built"]
    out = dict(n=int(len(y)), level=level, winner=res["winner"]["terms"], coef=res["winner"]["coef"], bits_saved_per_reading=res["bits_saved_per_reading"],
               sd_before=res["sd_before"], sd_after=res["sd_after"], holdout_gauss=res["holdout"], ranked=res["ranked"][:6], library=res["library"],
               verdict=Q.verdict(res), lookalikes=res["guards"].get("lookalikes"), group_confound=res["guards"].get("group_confound"))
    if boot:
        out["bootstrap_by_term"] = boot_terms(built, y, blk)
        nb = null_bits(built, y, blk); out["null_bits_saved"] = dict(max=max(nb), mean=float(np.mean(nb)), all=nb)
    alone = {}
    for i, n in enumerate(names):
        ii = np.where(fid == i)[0]
        r1 = E.run_case(TERMS, {k: v[ii] for k, v in ctx.items()}, y[ii], G, robust=ROBUST, name=f"A39 {n}")
        alone[n] = dict(n=int(len(ii)), winner=r1["winner"]["terms"], coef=r1["winner"]["coef"], bits_saved_per_reading=r1["bits_saved_per_reading"])
    out["each_fire_alone_mdl"] = alone
    return out


def winner_coef(out, t):
    """Coefficient of term t in the pooled winner (Gaussian, residual scale)."""
    w = out["winner"]; c = out["coef"]
    if isinstance(c, dict): return c.get(t)
    if isinstance(c, (list, tuple)) and len(c) == len(w) + 1: return c[1 + w.index(t)]
    return None


# ------------------------------------------------------------------------------------------------ checks
def checks(F, names, thin):
    out = {}
    # planted
    k = int(np.argmax([np.sum(f["p"] * (1 - f["p"])) for f in F])); rng = np.random.default_rng(39)
    Fp = []
    for i, f in enumerate(F):
        g = dict(f); g["y"] = (rng.random(len(f["y"])) < np.clip(f["p"], 1e-4, 1 - 1e-4)).astype(float)
        if i == k:
            xs = column("ssd", f["ctx"]); g["y"] = (rng.random(len(f["y"])) < lg(f["off"] + (-0.8) * xs)).astype(float)
        Fp.append(g)
    ctx, y, fid, blk, _ = residual_table(Fp, True, thin)
    built = E.assemble(TERMS, ctx, len(y)); L = E.library_info(built)
    w, _, _ = E.search(built, y, G, library_size=L, robust=ROBUST)
    by = {b.name: b for b in built}
    th = E.fit([by[t] for t in w["terms"]], y)[0] if w["terms"] else None
    sgn = None
    if "ssd" in w["terms"]: sgn = float(th[1 + w["terms"].index("ssd")])
    f = Fp[k]; xs = column("ssd", f["ctx"])
    b = float(logit_fit(np.column_stack([np.ones(len(xs)), xs]), f["y"], f["off"])[1])
    ok = ("ssd" in w["terms"]) and (sgn is not None and sgn < 0) and abs(b - (-0.8)) <= 0.3 * 0.8
    out["planted"] = dict(fire=names[k], rule="largest sum p(1-p) under M5", true_coef=-0.8, pooled_winner=w["terms"], ssd_gauss_coef=sgn,
                          logistic_refit_on_fire=b, within_30pct=abs(b + 0.8) <= 0.24, destroyed_drawn=int(f["y"].sum()), n_fire=int(len(f["y"])), pass_=bool(ok))
    # noise twin
    rng = np.random.default_rng(40); tw = {}
    Fn = []
    for f in F:
        g = dict(f); c = dict(f["ctx"]); c["ssd_m"] = c["ssd_m"][rng.permutation(len(c["ssd_m"]))]; g["ctx"] = c; Fn.append(g)
    for use_off in (True, False):
        ctx, y, fid, blk, _ = residual_table(Fn, use_off, thin)
        built = E.assemble(TERMS, ctx, len(y)); L = E.library_info(built)
        w, _, _ = E.search(built, y, G, library_size=L, robust=ROBUST)
        tw["offset" if use_off else "no_offset"] = dict(pooled_winner=w["terms"], pass_=("ssd" not in w["terms"]))
    out["noise_twin"] = dict(tw, pass_=all(v["pass_"] for v in tw.values()))
    return out


# ------------------------------------------------------------------------------------------------ main
def main():
    args = [a for a in sys.argv[1:] if "=" in a and not a.startswith("--")]
    outp = Path(sys.argv[sys.argv.index("--out") + 1])
    thin = int(next((a.split("=")[1] for a in sys.argv if a.startswith("--thin=")), 5))
    fires = {a.split("=", 1)[0]: a.split("=", 1)[1] for a in args}; names = list(fires); t0 = time.time()
    F = []
    for n, p in fires.items():
        f = load(p); f["name"] = n; f["col"] = {t.name: column(t.name, f["ctx"]) for t in TERMS}; F.append(f)
    state = json.loads(outp.read_text()) if outp.exists() else {}
    state.update(protocol="PROTOCOL-FIRE A39", thin=thin, terms=[t.name for t in TERMS], year_built="left out: no open year built (Overture carries none)")
    state["tables"] = {f["name"]: dict(n=int(len(f["y"])), destroyed=int(f["y"].sum()), rate=float(f["y"].mean()), m5_mean_p=float(f["p"].mean()),
                                       ssd_median_m=float(np.median(f["ctx"]["ssd_m"])), ssd_close_share=float(np.mean(f["ctx"]["ssd_m"] < 9.6)),
                                       nbr_lost_model_mean=float(f["ctx"]["nbr_lost"].mean()), no_footprint_15m_share=float(1 - f["joined"].mean()),
                                       rate_with_footprint=float(f["y"][f["joined"]].mean()) if f["joined"].any() else None,
                                       rate_no_footprint=float(f["y"][~f["joined"]].mean()) if (~f["joined"]).any() else None,
                                       popA=int(f["popA"].sum()), meta=f["meta"]) for f in F}
    save = lambda: (outp.parent.mkdir(parents=True, exist_ok=True), outp.write_text(json.dumps(state, indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o))))
    if "checks" not in state:
        state["checks"] = checks(F, names, thin); save(); print("checks", json.dumps(state["checks"], default=str), flush=True)
    for key, use_off in (("offset", True), ("no_offset", False)):
        if key in state.get("passes", {}):
            continue
        s = pooled_search(F, use_off, thin, names); print(key, "winner", s["winner"], s["coef"], flush=True)
        # signs per fire alone, LOFO logistic held-out bits, and the lead rule, for every term (named or not)
        base = lofo_bits(F, [], use_off); s["lofo_bits_without_term"] = dict(zip(names, base)); s["terms"] = {}
        ok_checks = state["checks"]["planted"]["pass_"] and state["checks"]["noise_twin"]["pass_"]
        for t in [x.name for x in TERMS]:
            sg = [per_fire_sign(F, i, t, use_off) for i in range(len(F))]
            c_all, b_all, _ = pooled_fit(F, list(range(len(F))), [t], use_off)
            gc = winner_coef(s, t); psign = np.sign(gc) if gc is not None else np.sign(b_all[0])
            lb = lofo_bits(F, [t], use_off)
            share = s["bootstrap_by_term"].get(t, 0.0)
            named = bool(t in s["winner"] and share >= 0.5 and s["bits_saved_per_reading"] > s["null_bits_saved"]["max"] and ok_checks)
            keep = int(sum(np.sign(v) == psign for v in sg)); low = int(sum(a < b for a, b in zip(lb, base)))
            s["terms"][t] = dict(in_pooled_winner=t in s["winner"], bootstrap_share=share, named=named, pooled_logistic_coef_per_sd=float(b_all[0]),
                                 pooled_sign=int(psign), sign_alone=dict(zip(names, sg)), keeps_sign_on=keep,
                                 lofo_bits_with_term=dict(zip(names, lb)), lowers_heldout_on=low,
                                 lead=bool(named and keep >= 6 and low >= 5), model_derived=t in MODEL_TERMS)
            print(key, t, "named", named, "keep", keep, "low", low, flush=True)
        state.setdefault("passes", {})[key] = s; save()
    # spacing-only model and the comparison
    if "spacing_only" not in state:
        nm = [t for t, v in state["passes"]["no_offset"]["terms"].items() if v["named"]]
        strict = [t for t in nm if t not in MODEL_TERMS]
        rows = {}
        so = lofo_bits(F, nm, False) if nm else lofo_bits(F, [], False)
        ss = lofo_bits(F, strict, False) if strict else lofo_bits(F, [], False)
        for i, f in enumerate(F):
            rows[f["name"]] = dict(spacing_only=so[i], spacing_only_no_model_terms=ss[i], M5=bits(f["y"], f["p"]), B0=bits(f["y"], np.full(len(f["y"]), B0)),
                                   B1=(bits(f["y"], f["b1"]) if np.all(np.isfinite(f["b1"])) else None), B2=bits(f["y"], f["b2"]),
                                   own_rate_in_sample=bits(f["y"], np.full(len(f["y"]), f["y"].mean())), n=int(len(f["y"])))
        beat = lambda k: sum(1 for r in rows.values() if r[k] is not None and r["spacing_only"] < r[k])
        state["spacing_only"] = dict(terms=nm, terms_no_model=strict, per_fire=rows, beats_M5_on=beat("M5"), beats_B0_on=beat("B0"),
                                     beats_B1_on=beat("B1"), B1_fires=sum(1 for r in rows.values() if r["B1"] is not None), beats_B2_on=beat("B2"),
                                     note="leave-one-fire-out; c_test = mean of the six training constants; B0-B2 in-sample on the calibration fires")
        # diagnostic only: the observed neighbour loss (uses the outcome), logistic per fire, no offset
        state["diagnostic_observed_neighbours"] = {f["name"]: dict(corr_with_y=float(np.corrcoef(f["obs"], f["y"])[0, 1]) if f["obs"].std() > 0 else None,
                                                                   corr_with_model_nbr=float(np.corrcoef(f["obs"], f["ctx"]["nbr_lost"])[0, 1]) if f["obs"].std() > 0 and f["ctx"]["nbr_lost"].std() > 0 else None)
                                                   for f in F}
        save()
    state["seconds_last"] = round(time.time() - t0, 1); save()
    print("spacing_only", json.dumps(state["spacing_only"], default=str), flush=True)
    print("leads", {k: [t for t, v in p["terms"].items() if v["lead"]] for k, p in state["passes"].items()}, "wrote", outp, flush=True)


if __name__ == "__main__":
    main()

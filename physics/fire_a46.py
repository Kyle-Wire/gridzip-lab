"""PROTOCOL-FIRE A46: which town-fire readings explain the houses M5 (pass 1) or M5+U1b (pass 2) gets wrong (exploration).

python physics/fire_a46.py <tables_dir> --out <json> [--lib all|ca] [--offset off_m5|off_u1b] [--thin=1|2|5|auto]

Tables: FireSim scripts/a46_tables.py, <fire>.npz per fire: y (destroyed 0/1), off_m5 (M5 log-odds, clipped at 1e-4,
as A39), off_u1b (the same from the A44 runs, when complete), blk3 (3 km block id), meta (JSON) and the readings named
by physlib.terms.URBAN_A46 (all seven fires) and, for DINS fires, CA_A46. Method as physics/fire_a45.py with the model's
offset in place (A39b): Bernoulli code, logit P = offset + c_fire + b . terms; planted check on house_embers (+0.8 per sd,
the fire with the largest sum p(1-p)); noise twin (every reading shuffled within fire); 19 within-fire permutations;
30 block-bootstrap re-searches; leave-one-fire-out held-out bits; each fire alone. Lead rule as written in A46.
"""
import json, math, sys, time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from physlib import engine as E, bernoulli as B, terms as T                 # noqa: E402
from physlib.guards import _resample                                        # noqa: E402

ALL = ["marshall_2021", "east_troublesome_2020", "almeda_2020", "tubbs_2017", "camp_2018", "eaton_2025", "palisades_2025"]
CA = ["tubbs_2017", "camp_2018", "eaton_2025", "palisades_2025"]
LIB = {"all": T.URBAN_A46, "ca": T.CA_A46}
PLANT = {"all": "house_embers", "ca": "roof_wood"}
NULL = "y"
RULE = {"all": (5, 5), "ca": (3, 3)}                                 # (lowers held-out on, keeps sign on); built_2008_on 2 of 3


def lg(z): return 1.0 / (1.0 + np.exp(-z))


def load(d, fz, lib, offk):
    z = np.load(Path(d) / f"{fz}.npz", allow_pickle=False); keys = {k for t in LIB[lib] for k in t.needs}
    if offk not in z.files: raise SystemExit(f"{fz}: no {offk} column (pass 2 waits for A44)")
    ctx = {k: z[k].astype(float) for k in keys if k in z.files}
    return dict(name=fz, y=z["y"].astype(float), off=z[offk].astype(float), blk=z["blk3"].astype(np.int64), ctx=ctx, meta=json.loads(str(z["meta"])))


def lib_for(F, lib):
    have = set.intersection(*[set(f["ctx"]) for f in F])               # a term runs only where every fire has its readings
    return [t for t in LIB[lib] if set(t.needs) <= have]


def stack(F, thin):
    r = [np.arange(0, len(f["y"]), thin) for f in F]
    ctx = {k: np.concatenate([f["ctx"][k][ri] for f, ri in zip(F, r)]) for k in F[0]["ctx"]}
    y = np.concatenate([f["y"][ri] for f, ri in zip(F, r)]); off = np.concatenate([f["off"][ri] for f, ri in zip(F, r)])
    gr = np.concatenate([np.full(len(ri), i) for i, ri in enumerate(r)]); blk = np.concatenate([f["blk"][ri] + 10 ** 9 * i for i, (f, ri) in enumerate(zip(F, r))])
    return ctx, y, off, gr, blk


def col(L, name, ctx):
    t = next(t for t in L if t.name == name); v = np.asarray(t.build(ctx), float).reshape(len(next(iter(ctx.values()))), -1)[:, 0]
    return v - v.mean()


def sign_alone(L, f, t):
    x = col(L, t, f["ctx"]); s = x.std()
    if s < 1e-12: return 0.0
    X = np.column_stack([np.ones(len(x)), x / s]); return float(B.logit_fit(X, f["y"], f["off"])[1] / s)


def search(L, F, thin):
    ctx, y, off, gr, blk = stack(F, thin); bl = E.assemble(L, ctx, len(y)); info = E.library_info(bl)
    w, ranked, _ = B.search(bl, y, off, gr, info); return w, ranked, bl, info, (ctx, y, off, gr, blk)


def checks(L, F, lib, thin):
    out = {}; rng = np.random.default_rng(46); pt = PLANT[lib]
    k = int(np.argmax([np.sum(lg(f["off"]) * (1 - lg(f["off"]))) for f in F])); Fp = []
    for i, f in enumerate(F):
        g = dict(f); z = 0.0
        if i == k: x = col(L, pt, f["ctx"]); z = 0.8 * x / (x.std() + 1e-12)
        g["y"] = (rng.random(len(f["y"])) < lg(f["off"] + z)).astype(float); Fp.append(g)
    w, _, _, _, _ = search(L, Fp, thin)
    s1 = sign_alone(L, Fp[k], pt) * col(L, pt, Fp[k]["ctx"]).std()
    out["planted"] = dict(fire=F[k]["name"], term=pt, true_coef_per_sd=0.8, pooled_winner=w["terms"], fire_alone_coef_per_sd=s1,
                          pass_=bool(pt in w["terms"] and w["coef"][pt] > 0 and abs(s1 - 0.8) <= 0.24))
    rng = np.random.default_rng(47); Fn = []
    for f in F:
        g = dict(f); p = rng.permutation(len(f["y"])); g["ctx"] = {kk: v[p] for kk, v in f["ctx"].items()}; Fn.append(g)
    w, _, _, _, _ = search(L, Fn, thin); out["noise_twin"] = dict(pooled_winner=w["terms"], pass_=not w["terms"])
    return out


def run(d, lib, offk, thin_arg, st, save):
    names = ALL if lib == "all" else CA; F = [load(d, fz, lib, offk) for fz in names]; L = lib_for(F, lib)
    S = st.setdefault(f"{lib}:{offk}", {}); S["library"] = [t.name for t in L]
    S["tables"] = {f["name"]: dict(n=int(len(f["y"])), destroyed=int(f["y"].sum()), meta=f["meta"]) for f in F}
    thins = [1, 2, 5] if thin_arg == "auto" else [int(thin_arg)]
    for th in thins:                                                     # A46: the smallest thinning at which the noise twin passes
        c = checks(L, F, lib, th); S.setdefault("checks_by_thin", {})[str(th)] = c; save()
        print(lib, offk, "thin", th, json.dumps(c), flush=True)
        if c["noise_twin"]["pass_"]: break
    thin = th; S["thin"] = thin; ok = c["planted"]["pass_"] and c["noise_twin"]["pass_"]
    w, ranked, bl, info, (ctx, y, off, gr, blk) = search(L, F, thin)
    none = next(r for r in ranked if not r["terms"]); saved = (none["total_bits"] - w["total_bits"]) / len(y)
    rng = np.random.default_rng(1); nb = []
    for _ in range(19):
        if NULL == "readings":                                          # A46 pass 2 fix: shuffle the readings within each fire, keep y and the offset
            pm = np.arange(len(y))
            for i in range(len(F)):
                ii = np.where(gr == i)[0]; pm[ii] = ii[rng.permutation(len(ii))]
            blp = E.assemble(L, {k: v[pm] for k, v in ctx.items()}, len(y)); wp, rp, _ = B.search(blp, y, off, gr, E.library_info(blp))
        else:                                                           # as written in A46: y permuted within fire (breaks the offset link)
            yp = y.copy()
            for i in range(len(F)):
                ii = np.where(gr == i)[0]; yp[ii] = yp[rng.permutation(ii)]
            wp, rp, _ = B.search(bl, yp, off, gr, info)
        n0 = next(r for r in rp if not r["terms"]); nb.append((n0["total_bits"] - wp["total_bits"]) / len(y))
    rng = np.random.default_rng(0); sel = {}
    for _ in range(30):
        wb, _, _ = B.search(bl, y, off, gr, info, rows=_resample(rng, len(y), blk))
        for t in wb["terms"]: sel[t] = sel.get(t, 0) + 1
    cf, yf, of, gf, _ = stack(F, 1); bf = E.assemble(L, cf, len(yf)); low_n, keep_n = RULE[lib]; terms = {}
    for t in [b.name for b in bl]:
        idx = [i for i, f in enumerate(F) if col(L, t, f["ctx"]).std() > 1e-12]        # fires where the term varies
        folds = {F[i]["name"]: B.holdout(bf, [t], yf, of, gf, np.where(gf != i)[0], np.where(gf == i)[0]) for i in idx}
        sg = {F[i]["name"]: sign_alone(L, F[i], t) for i in range(len(F))}
        ps = np.sign(w["coef"][t]) if t in w["coef"] else np.sign(np.median([v for v in sg.values() if v != 0] or [0]))
        keep = int(sum(v != 0 and np.sign(v) == ps for v in sg.values())) if ps != 0 else 0; low = int(sum(f_["transfers"] for f_ in folds.values()))
        lo, ke = (2, 2) if t.startswith("built_2008_on") else (low_n, keep_n)
        terms[t] = dict(in_winner=t in w["terms"], bootstrap_share=sel.get(t, 0) / 30, named=bool(t in w["terms"] and sel.get(t, 0) >= 15 and saved > max(nb)),
                        pooled_sign=int(ps), keeps_sign_on=keep, lowers_heldout_on=low, fires_varying=len(idx), sign_per_fire=sg, heldout=folds,
                        lead=bool(ok and keep >= ke and low >= lo))
    S.update(winner=w["terms"], coef=w["coef"], bits_saved_per_reading=saved, null_bits_saved=dict(max=max(nb), mean=float(np.mean(nb))), terms=terms,
             leads=[t for t, v in terms.items() if v["lead"]], checks_pass=ok)
    save(); print(lib, offk, "winner", w["terms"], "leads", S["leads"], flush=True)


def main():
    d = sys.argv[1]; outp = Path(sys.argv[sys.argv.index("--out") + 1])
    arg = lambda k, dflt: next((a.split("=", 1)[1] for a in sys.argv if a.startswith(f"--{k}=")), dflt)
    lib, offk, thin = arg("lib", "all"), arg("offset", "off_m5"), arg("thin", "auto")
    st = json.loads(outp.read_text()) if outp.exists() else {}; t0 = time.time()
    global NULL; NULL = arg("null", "y"); st[f"null_{lib}:{offk}"] = NULL
    st["protocol"] = "PROTOCOL-FIRE A46 (exploration): house-level Bernoulli compressor on town-fire terms, model offset, no model change"
    st["library_all"] = {k: [dict(name=t.name, formula=t.formula, meaning=t.meaning, group=t.group) for t in v] for k, v in LIB.items()}
    save = lambda: (outp.parent.mkdir(parents=True, exist_ok=True), outp.write_text(json.dumps(st, indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o))))
    run(d, lib, offk, thin, st, save); st["seconds_last"] = round(time.time() - t0, 1); save(); print("wrote", outp, flush=True)


if __name__ == "__main__":
    main()

"""PROTOCOL-FIRE A45 step 1: which readings of a 30 m cell say where M5's spread went wrong (exploration).

python physics/fire_a45.py <tables_dir> --out <json> [--side over|miss ...]

Tables: FireSim scripts/a45_cell_tables.py, <fire>_over.npz and <fire>_miss.npz for the seven fires (saved A41 M5 runs,
one row per (30 m cell, seed), at most 10,000 rows per side per fire). Two searches, run separately:
- over side: y = 1 over-burned (the seed burned the cell, the mapped outline does not hold it), 0 agreed;
- miss side: y = 1 missed (the mapped outline holds the cell, the seed did not burn it), 0 agreed.
Method (physics/fire_a39b.py's, with no M5 offset: the outcome is the model's own error):
- Bernoulli code (physlib/bernoulli.py), logit P = c_fire + b . terms, library physlib.terms.SPREAD_A45 (terms whose
  readings a side lacks are skipped: the over side has the arrival-hour readings, the miss side only window readings);
- 19 within-fire permutations of y (null), 30 block-bootstrap re-searches (3 km blocks), each fire alone;
- held-out bits: each term alone with fire constants, fit on six fires, scored on the seventh with the mean constant;
- planted check (as A21/A39): y drawn at each fire's own rate everywhere, and on the fire with the largest sum p(1-p)
  from logit = logit(rate) + 0.8 z, z = the planted term standardised on that fire (over side: wind_arrival; miss side:
  fuel_timber). Pass: the pooled search names the planted term with a positive coefficient and its refit on that fire
  alone is within 30 % of 0.8 per sd;
- noise twin: every reading shuffled within each fire, real y. Pass: the pooled winner is empty;
- lead rule as written in A45: a term lowers held-out bits on at least 5 of 7 fires and keeps its sign (fitted on the
  fire alone, against the pooled sign; a term constant on a fire keeps no sign there) on at least 5 of 7. Leads count
  only if both checks pass. "Named" (in the
  pooled winner, bootstrap >= 0.5, bits saved above the null maximum) is reported beside it.
"""
import json, sys, time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from physlib import engine as E, bernoulli as B, terms as T                 # noqa: E402
from physlib.guards import _resample                                        # noqa: E402

ORDER = ["marshall_2021", "east_troublesome_2020", "almeda_2020", "tubbs_2017", "camp_2018", "eaton_2025", "palisades_2025"]
PLANT = {"over": "wind_arrival", "miss": "fuel_timber"}
NOT_READINGS = {"y", "blk3", "seed", "meta"}


def load(d, fz, side):
    z = np.load(Path(d) / f"{fz}_{side}.npz", allow_pickle=False)
    ctx = {k: z[k].astype(float) for k in z.files if k not in NOT_READINGS}
    return dict(name=fz, y=z["y"].astype(float), blk=z["blk3"].astype(np.int64), ctx=ctx, meta=json.loads(str(z["meta"])))


def stack(F):
    ctx = {k: np.concatenate([f["ctx"][k] for f in F]) for k in F[0]["ctx"]}
    y = np.concatenate([f["y"] for f in F]); gr = np.concatenate([np.full(len(f["y"]), i) for i, f in enumerate(F)])
    blk = np.concatenate([f["blk"] + 10 ** 9 * i for i, f in enumerate(F)])
    return ctx, y, gr, blk


def built_of(ctx, n): return E.assemble(T.SPREAD_A45, ctx, n)


def col(name, ctx):
    t = next(t for t in T.SPREAD_A45 if t.name == name); v = np.asarray(t.build(ctx), float).reshape(len(next(iter(ctx.values()))), -1)[:, 0]
    return v - v.mean()


def lg(z): return 1.0 / (1.0 + np.exp(-z))


def sign_alone(f, t):
    x = col(t, f["ctx"]); s = x.std()
    if s < 1e-12: return 0.0
    X = np.column_stack([np.ones(len(x)), x / s])
    return float(B.logit_fit(X, f["y"], np.zeros(len(x)))[1] / s)


def search(F, y=None):
    ctx, y0, gr, blk = stack(F); y = y0 if y is None else y; bl = built_of(ctx, len(y)); L = E.library_info(bl)
    w, ranked, _ = B.search(bl, y, np.zeros(len(y)), gr, L)
    return w, ranked, bl, L, (ctx, y, gr, blk)


def checks(F, side):
    out = {}; rng = np.random.default_rng(45); rate = [float(np.clip(f["y"].mean(), 1e-3, 1 - 1e-3)) for f in F]
    k = int(np.argmax([len(f["y"]) * r * (1 - r) for f, r in zip(F, rate)])); pt = PLANT[side]; Fp = []
    for i, f in enumerate(F):
        g = dict(f); g["y"] = (rng.random(len(f["y"])) < rate[i]).astype(float)
        if i == k:
            z = col(pt, f["ctx"]); z = z / (z.std() + 1e-12)
            g["y"] = (rng.random(len(f["y"])) < lg(np.log(rate[i] / (1 - rate[i])) + 0.8 * z)).astype(float)
        Fp.append(g)
    w, _, _, _, _ = search(Fp)
    grp = next(t.group for t in T.SPREAD_A45 if t.name == pt); hit = [t for t in w["terms"] if next(x.group for x in T.SPREAD_A45 if x.name == t) == grp]
    s1 = sign_alone(Fp[k], pt) * col(pt, Fp[k]["ctx"]).std()
    out["planted"] = dict(fire=F[k]["name"], term=pt, true_coef_per_sd=0.8, pooled_winner=w["terms"], pooled_coef={t: w["coef"][t] for t in hit},
                          fire_alone_coef_per_sd=s1, pass_=bool(pt in w["terms"] and w["coef"][pt] > 0 and abs(s1 - 0.8) <= 0.24))
    rng = np.random.default_rng(46); Fn = []
    for f in F:
        g = dict(f); p = rng.permutation(len(f["y"])); g["ctx"] = {kk: v[p] for kk, v in f["ctx"].items()}; Fn.append(g)
    w, _, _, _, _ = search(Fn)
    out["noise_twin"] = dict(pooled_winner=w["terms"], pass_=not w["terms"])
    return out


def run_side(d, side, st, save):
    F = [load(d, fz, side) for fz in FIRES]; names = [f["name"] for f in F]; S = st.setdefault(side, {})
    S["tables"] = {f["name"]: dict(n=int(len(f["y"])), y_mean=float(f["y"].mean()), meta=f["meta"]) for f in F}
    if "checks" not in S:
        S["checks"] = checks(F, side); save(); print(side, "checks", json.dumps(S["checks"]), flush=True)
    ok = S["checks"]["planted"]["pass_"] and S["checks"]["noise_twin"]["pass_"]
    if "winner" in S:                                                 # recount from the stored signs (a term constant on a fire keeps no sign)
        for t, v in S["terms"].items():
            ps = v["pooled_sign"]; v["keeps_sign_on"] = int(sum(x != 0 and np.sign(x) == ps for x in v["sign_per_fire"].values())) if ps != 0 else 0
            v["lead"] = bool(ok and v["keeps_sign_on"] >= 5 and v["lowers_heldout_on"] >= 5)
        save(); print(side, "recounted leads", [t for t, v in S["terms"].items() if v["lead"]], flush=True); return
    w, ranked, bl, L, (ctx, y, gr, blk) = search(F)
    none = next(r for r in ranked if not r["terms"]); saved = (none["total_bits"] - w["total_bits"]) / len(y)
    rng = np.random.default_rng(1); nb = []
    for _ in range(19):
        yp = y.copy()
        for i in range(len(F)):
            ii = np.where(gr == i)[0]; yp[ii] = yp[rng.permutation(ii)]
        wp, rp, _ = B.search(bl, yp, np.zeros(len(y)), gr, L); n0 = next(r for r in rp if not r["terms"]); nb.append((n0["total_bits"] - wp["total_bits"]) / len(y))
    rng = np.random.default_rng(0); sel = {}
    for _ in range(30):
        rows = _resample(rng, len(y), blk); wb, _, _ = B.search(bl, y, np.zeros(len(y)), gr, L, rows=rows)
        for t in wb["terms"]: sel[t] = sel.get(t, 0) + 1
    alone = {}
    for i, n in enumerate(names):
        ii = np.where(gr == i)[0]; bi = built_of({k: v[ii] for k, v in ctx.items()}, len(ii))
        wi, _, _ = B.search(bi, y[ii], np.zeros(len(ii)), np.zeros(len(ii), int), E.library_info(bi)); alone[n] = dict(winner=wi["terms"], coef=wi["coef"])
    terms = {}
    for t in [b.name for b in bl]:
        folds = [B.holdout(bl, [t], y, np.zeros(len(y)), gr, np.where(gr != i)[0], np.where(gr == i)[0]) for i in range(len(F))]
        sg = [sign_alone(f, t) for f in F]
        ps = np.sign(w["coef"][t]) if t in w["coef"] else np.sign(np.median(sg))
        share = sel.get(t, 0) / 30; named = bool(t in w["terms"] and share >= 0.5 and saved > max(nb))
        keep = int(sum(v != 0 and np.sign(v) == ps for v in sg)) if ps != 0 else 0; low = int(sum(f_["transfers"] for f_ in folds))
        terms[t] = dict(in_winner=t in w["terms"], bootstrap_share=share, named=named, pooled_sign=int(ps), keeps_sign_on=keep, lowers_heldout_on=low,
                        sign_per_fire=dict(zip(names, sg)), heldout=dict(zip(names, folds)), lead=bool(ok and keep >= 5 and low >= 5))
    wf = [B.holdout(bl, w["terms"], y, np.zeros(len(y)), gr, np.where(gr != i)[0], np.where(gr == i)[0]) for i in range(len(F))] if w["terms"] else []
    S.update(winner=w["terms"], coef=w["coef"], bits_saved_per_reading=saved, null_bits_saved=dict(max=max(nb), mean=float(np.mean(nb))),
             bootstrap_by_term={k: v / 30 for k, v in sel.items()}, each_fire_alone=alone, terms=terms, winner_heldout=dict(zip(names, wf)),
             library=[b.name for b in bl])
    save(); print(side, "winner", w["terms"], {k: round(v, 3) for k, v in w["coef"].items()}, "leads", [t for t, v in terms.items() if v["lead"]], flush=True)


FIRES = ORDER


def main():
    global FIRES
    if "--fires" in sys.argv:   # A52 rehearsal: the three rehearsal fires only (the 5-of-7 lead rule cannot be met; "named" is what is read)
        FIRES = sys.argv[sys.argv.index("--fires") + 1].split(",")
    d = sys.argv[1]; outp = Path(sys.argv[sys.argv.index("--out") + 1])
    sides = [sys.argv[i + 1] for i, a in enumerate(sys.argv) if a == "--side"] or ["over", "miss"]
    st = json.loads(outp.read_text()) if outp.exists() else {}; t0 = time.time()
    st.update(protocol="PROTOCOL-FIRE A45 step 1 (exploration): cell-level Bernoulli compressor on over-burned and missed cells, no model change",
              lead_rule=dict(lowers_heldout_at_least=5, keeps_sign_at_least=5, fires=7, needs_checks_pass=True), fires=FIRES,
              library_all=[dict(name=t.name, formula=t.formula, meaning=t.meaning, group=t.group) for t in T.SPREAD_A45])
    save = lambda: (outp.parent.mkdir(parents=True, exist_ok=True), outp.write_text(json.dumps(st, indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o))))
    for side in sides:
        run_side(d, side, st, save)
    st["seconds_last"] = round(time.time() - t0, 1); save(); print("wrote", outp, flush=True)


if __name__ == "__main__":
    main()

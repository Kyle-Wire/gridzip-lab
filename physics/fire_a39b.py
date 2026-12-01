"""A39 again with the Bernoulli code (physlib/bernoulli.py): exploration, not A39's rule run.

python physics/fire_a39b.py <name>=<a39 table.npz> [...] --out <json> [--thin=5]

Same tables, library, passes, planted check, noise twin and lead rule as physics/fire_a39.py, but the MDL search codes
the 0/1 outcome directly (logit P = offset + c_fire + b . terms), so the search, the signs, the sizes and the held-out
bits all come from one model. Differences from A39, said in the output:
- the planted size check reads the Bernoulli coefficient of ssd directly;
- the null: y permuted inside each fire (19 times), as the 0/1 code cannot take block-shuffled real values;
- held-out bits per building are unclipped Bernoulli bits (fit on six fires, c_test = mean of the six constants).
"""
import json, math, sys, time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "physics"))
from physlib import engine as E, bernoulli as B                          # noqa: E402
from physlib.guards import _resample                                     # noqa: E402
import fire_a39 as A                                                     # noqa: E402


def stack(F, use_off, thin, yfield="y"):
    ctx, y, off, gr, blk = {}, [], [], [], []
    for i, f in enumerate(F):
        r = np.arange(0, len(f["y"]), thin)
        y.append(f[yfield][r]); off.append(f["off"][r] if use_off else np.zeros(len(r))); gr.append(np.full(len(r), i)); blk.append(f["blk3"][r] + 10 ** 7 * i)
        for k, v in f["ctx"].items():
            ctx.setdefault(k, []).append(v[r])
    return {k: np.concatenate(v) for k, v in ctx.items()}, np.concatenate(y), np.concatenate(off), np.concatenate(gr), np.concatenate(blk)


def run(F, use_off, thin):
    ctx, y, off, gr, _ = stack(F, use_off, thin); built = E.assemble(A.TERMS, ctx, len(y)); L = E.library_info(built)
    w, ranked, ns = B.search(built, y, off, gr, L)
    return w, ranked, built, (ctx, y, off, gr, L)


def checks(F, names, thin):
    out = {}; k = int(np.argmax([np.sum(f["p"] * (1 - f["p"])) for f in F])); rng = np.random.default_rng(39); Fp = []
    for i, f in enumerate(F):                                       # the same draw as fire_a39.py
        g = dict(f); g["y"] = (rng.random(len(f["y"])) < np.clip(f["p"], 1e-4, 1 - 1e-4)).astype(float)
        if i == k:
            xs = A.column("ssd", f["ctx"]); g["y"] = (rng.random(len(f["y"])) < A.lg(f["off"] + (-0.8) * xs)).astype(float)
        Fp.append(g)
    w, _, _, _ = run(Fp, True, thin)
    c = w["coef"].get("ssd")
    # size on the planted fire alone, every building (the pooled coefficient mixes six fires with no effect)
    f = Fp[k]; ctx1 = f["ctx"]; b1 = E.assemble(A.TERMS, ctx1, len(f["y"])); by = {b.name: b for b in b1}
    s1 = B.score([by["ssd"]], f["y"], f["off"], np.zeros(len(f["y"]), int), E.library_info(b1))["coef"]["ssd"]
    out["planted"] = dict(fire=names[k], true_coef=-0.8, pooled_winner=w["terms"], pooled_ssd_coef=c, fire_alone_ssd_coef=s1,
                          pass_=bool(c is not None and c < 0 and abs(s1 + 0.8) <= 0.24))
    rng = np.random.default_rng(40); Fn = []
    for f in F:
        g = dict(f); cc = dict(f["ctx"]); cc["ssd_m"] = cc["ssd_m"][rng.permutation(len(cc["ssd_m"]))]; g["ctx"] = cc; Fn.append(g)
    tw = {}
    for use_off in (True, False):
        w, _, _, _ = run(Fn, use_off, thin); tw["offset" if use_off else "no_offset"] = dict(pooled_winner=w["terms"], pass_="ssd" not in w["terms"])
    out["noise_twin"] = dict(tw, pass_=all(v["pass_"] for v in tw.values()))
    return out


def main():
    args = [a for a in sys.argv[1:] if "=" in a and not a.startswith("--")]
    outp = Path(sys.argv[sys.argv.index("--out") + 1]); thin = int(next((a.split("=")[1] for a in sys.argv if a.startswith("--thin=")), 5))
    fires = {a.split("=", 1)[0]: a.split("=", 1)[1] for a in args}; names = list(fires); t0 = time.time(); F = []
    for n, p in fires.items():
        f = A.load(p); f["name"] = n; f["col"] = {t.name: A.column(t.name, f["ctx"]) for t in A.TERMS}; F.append(f)
    st = json.loads(outp.read_text()) if outp.exists() else {}
    st.update(protocol="A39 with the Bernoulli code (exploration; A39's own run is physics/fire_a39.py)", thin=thin)
    save = lambda: (outp.parent.mkdir(parents=True, exist_ok=True), outp.write_text(json.dumps(st, indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o))))
    if "checks" not in st:
        st["checks"] = checks(F, names, thin); save(); print("checks", json.dumps(st["checks"]), flush=True)
    ok = st["checks"]["planted"]["pass_"] and st["checks"]["noise_twin"]["pass_"]
    global KEEP, LOW                                                  # A39 6 of 7 and 5 of 7, scaled to the fires given
    KEEP, LOW = math.ceil(6 * len(F) / 7), math.ceil(5 * len(F) / 7); st["lead_rule"] = dict(keeps_sign_at_least=KEEP, lowers_heldout_at_least=LOW, fires=len(F))
    # full-row arrays for held-out bits
    for key, use_off in (("offset", True), ("no_offset", False)):
        if key in st.get("passes", {}): continue
        w, ranked, built, (ctx, y, off, gr, L) = run(F, use_off, thin)
        none = next(r for r in ranked if not r["terms"]); saved = (none["total_bits"] - w["total_bits"]) / len(y)
        rng = np.random.default_rng(1); nb = []
        for _ in range(19):
            yp = y.copy()
            for i in range(len(F)):
                ii = np.where(gr == i)[0]; yp[ii] = yp[rng.permutation(ii)]
            wp, rp, _ = B.search(built, yp, off, gr, L); n0 = next(r for r in rp if not r["terms"]); nb.append((n0["total_bits"] - wp["total_bits"]) / len(y))
        _, _, _, blk = None, None, None, stack(F, use_off, thin)[4]
        rng = np.random.default_rng(0); sel = {}
        for _ in range(30):
            rows = _resample(rng, len(y), blk); wb, _, _ = B.search(built, y, off, gr, L, rows=rows)
            for t in wb["terms"]: sel[t] = sel.get(t, 0) + 1
        alone = {}
        for i, n in enumerate(names):
            ii = np.where(gr == i)[0]; bi = E.assemble(A.TERMS, {k: v[ii] for k, v in ctx.items()}, len(ii))
            wi, _, _ = B.search(bi, y[ii], off[ii], np.zeros(len(ii), int), E.library_info(bi)); alone[n] = dict(winner=wi["terms"], coef=wi["coef"])
        # held-out, every building
        cf, yf, of, gf, _ = stack(F, use_off, 1); bf = E.assemble(A.TERMS, cf, len(yf))
        terms = {}
        for t in [x.name for x in A.TERMS]:
            folds = [B.holdout(bf, [t], yf, of, gf, np.where(gf != i)[0], np.where(gf == i)[0]) for i in range(len(F))]
            sg = [A.per_fire_sign(F, i, t, use_off) for i in range(len(F))]
            ps = np.sign(w["coef"][t]) if t in w["coef"] else np.sign(np.median(sg))
            share = sel.get(t, 0) / 30; named = bool(t in w["terms"] and share >= 0.5 and saved > max(nb) and ok)
            keep = int(sum(np.sign(v) == ps for v in sg)); low = int(sum(f_["transfers"] for f_ in folds))
            terms[t] = dict(in_winner=t in w["terms"], bootstrap_share=share, named=named, pooled_sign=int(ps), keeps_sign_on=keep, lowers_heldout_on=low,
                            heldout=dict(zip(names, folds)), lead=bool(named and keep >= KEEP and low >= LOW), model_derived=t in A.MODEL_TERMS)
        wf = [B.holdout(bf, w["terms"], yf, of, gf, np.where(gf != i)[0], np.where(gf == i)[0]) for i in range(len(F))] if w["terms"] else []
        st.setdefault("passes", {})[key] = dict(winner=w["terms"], coef=w["coef"], bits_saved_per_reading=saved, null_bits_saved=dict(max=max(nb), mean=float(np.mean(nb))),
                                                bootstrap_by_term={k: v / 30 for k, v in sel.items()}, each_fire_alone=alone, terms=terms,
                                                winner_heldout=dict(zip(names, wf)))
        save(); print(key, "winner", w["terms"], {k: round(v, 3) for k, v in w["coef"].items()}, "leads", [t for t, v in terms.items() if v["lead"]], flush=True)
    if "spacing_only" not in st:                                      # as fire_a39.py: no offset, fire constants + the named terms
        nm = [t for t, v in st["passes"]["no_offset"]["terms"].items() if v["named"]]; strict = [t for t in nm if t not in A.MODEL_TERMS]
        so = A.lofo_bits(F, nm, False); ss = A.lofo_bits(F, strict, False); rows = {}
        for i, f in enumerate(F):
            rows[f["name"]] = dict(spacing_only=so[i], spacing_only_no_model_terms=ss[i], M5=A.bits(f["y"], f["p"]), B0=A.bits(f["y"], np.full(len(f["y"]), A.B0)),
                                   B1=(A.bits(f["y"], f["b1"]) if np.all(np.isfinite(f["b1"])) else None), B2=A.bits(f["y"], f["b2"]), n=int(len(f["y"])))
        beat = lambda k: sum(1 for r in rows.values() if r[k] is not None and r["spacing_only"] < r[k])
        st["spacing_only"] = dict(terms=nm, terms_no_model=strict, per_fire=rows, beats_M5_on=beat("M5"), beats_B0_on=beat("B0"), beats_B1_on=beat("B1"),
                                  B1_fires=sum(1 for r in rows.values() if r["B1"] is not None), beats_B2_on=beat("B2"),
                                  note="leave-one-fire-out logistic (fire_a39.lofo_bits), bits clipped to [0.005, 0.995] as A39")
        save(); print("spacing_only", json.dumps({k: v for k, v in st["spacing_only"].items() if k != "per_fire"}), flush=True)
    st["tables"] = {f["name"]: dict(n=int(len(f["y"])), destroyed=int(f["y"].sum()), ssd_median_m=float(np.median(f["ctx"]["ssd_m"])),
                                    ssd_close_share=float(np.mean(f["ctx"]["ssd_m"] < 9.6)), meta=f["meta"]) for f in F}
    st["seconds_last"] = round(time.time() - t0, 1); save(); print("wrote", outp, flush=True)


if __name__ == "__main__":
    main()

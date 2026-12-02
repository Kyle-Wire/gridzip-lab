"""PROTOCOL-FIRE A43 step 2: does the fire's reach through towns explain M5's house errors? (exploration)

python physics/fire_a43.py <name>=<a43 table.npz> [...] --out <json> [--thin=5]

Tables: FireSim scripts/a43_terms_tables.py (the A40-correction tables, runs/diag_tables, plus the A43 readings).
Method: physics/fire_a39b.py unchanged (Bernoulli code, offset and no-offset passes, 19 within-fire permutation nulls,
30 block-bootstrap re-searches, leave-one-fire-out held-out bits, A39's lead rule scaled to the fires given), with:
- library: A39's terms with the model's neighbours-lost untimed (house_neighbours_any, A40 correction) in place of the
  timed one, plus physlib.terms.URBAN_FIRE's urban_path, urban_path_u1 and fm9_crossing. The distance to the nearest
  burnable non-urban cell is A35's wildland_edge (the same quantity), already in the library;
- planted check (as A21/A39): y drawn from M5 everywhere, and on the fire with the largest sum p(1-p) from
  logit = M5 offset + 0.8 z, z = urban_path standardised on that fire. Pass: the pooled offset search names
  urban_path (or urban_path_u1, the same group) positive and the refit on that fire alone is within 30 % of 0.8 per sd;
- noise twin: path91, pathU1 and t9_min each shuffled within each fire, real y; pass if no urban term is in either
  pooled winner.
"""
import json, sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "physics"))
from physlib import engine as E, bernoulli as B, terms as T                 # noqa: E402
import fire_a39 as A                                                       # noqa: E402
import fire_a39b as A9                                                     # noqa: E402

OLD = ["building_density", "house_canopy", "house_flame", "house_embers", "wildland_edge", "ssd", "ssd_close"]
URB = ["urban_path", "urban_path_u1", "fm9_crossing"]
A.TERMS = [t for t in A.TERMS if t.name in OLD] + [t for t in T.URBAN_FIRE if t.name in URB + ["house_neighbours_any"]]
A.MODEL_TERMS = {"house_flame", "house_embers", "house_neighbours_any"}
assert sorted(t.name for t in A.TERMS) == sorted(OLD + URB + ["house_neighbours_any"])
_load = A.load


def load(path):
    f = _load(path); d = np.load(path, allow_pickle=False)
    for k in ("path91", "pathU1", "t9_min", "nbr_any"):
        f["ctx"][k] = d[k].astype(float)
    return f


A.load = load


def checks(F, names, thin):
    out = {}; k = int(np.argmax([np.sum(f["p"] * (1 - f["p"])) for f in F])); rng = np.random.default_rng(43); Fp = []
    for i, f in enumerate(F):
        g = dict(f); g["y"] = (rng.random(len(f["y"])) < np.clip(f["p"], 1e-4, 1 - 1e-4)).astype(float)
        if i == k:
            z = A.column("urban_path", f["ctx"]); z = z / (z.std() + 1e-12)
            g["y"] = (rng.random(len(f["y"])) < A.lg(f["off"] + 0.8 * z)).astype(float)
        Fp.append(g)
    w, _, _, _ = A9.run(Fp, True, thin)
    hit = [t for t in w["terms"] if t in ("urban_path", "urban_path_u1")]
    f = Fp[k]; b1 = E.assemble(A.TERMS, f["ctx"], len(f["y"])); by = {b.name: b for b in b1}
    sd = float(A.column("urban_path", f["ctx"]).std())
    s1 = B.score([by["urban_path"]], f["y"], f["off"], np.zeros(len(f["y"]), int), E.library_info(b1))["coef"]["urban_path"] * sd
    out["planted"] = dict(fire=names[k], true_coef_per_sd=0.8, pooled_winner=w["terms"], pooled_coef={t: w["coef"][t] for t in hit},
                          fire_alone_coef_per_sd=s1, pass_=bool(hit and all(w["coef"][t] > 0 for t in hit) and abs(s1 - 0.8) <= 0.24))
    rng = np.random.default_rng(44); Fn = []
    for f in F:
        g = dict(f); cc = dict(f["ctx"])
        for key in ("path91", "pathU1", "t9_min"):
            cc[key] = cc[key][rng.permutation(len(cc[key]))]
        g["ctx"] = cc; Fn.append(g)
    tw = {}
    for use_off in (True, False):
        w, _, _, _ = A9.run(Fn, use_off, thin); tw["offset" if use_off else "no_offset"] = dict(pooled_winner=w["terms"], pass_=not any(t in URB for t in w["terms"]))
    out["noise_twin"] = dict(tw, pass_=all(v["pass_"] for v in tw.values()))
    return out


A9.checks = checks

if __name__ == "__main__":
    A9.main()
    outp = Path(sys.argv[sys.argv.index("--out") + 1]); st = json.loads(outp.read_text())
    st["protocol"] = "PROTOCOL-FIRE A43 step 2 (exploration): fire_a39b.py's method with the urban reach terms; planted urban_path +0.8/sd"
    st["library"] = [dict(name=t.name, formula=t.formula, meaning=t.meaning) for t in A.TERMS]
    outp.write_text(json.dumps(st, indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o)))

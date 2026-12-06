"""PROTOCOL-FIRE A52 step 0 (cycle-1 triage, 6 Dec 2026): how much of the fire-size error is the reference outline?

Exploration on DEV outputs only (A34 M4 = M5 spread for the four calibration fires; A38 M5 windows for the five spent
blind fires). No fire run, no model change, no A42 data. Reads FireSim result JSONs, writes one JSON.

  python physics/fire_a52.py <firesim>/results --out physics/fire/a52_outline_qa.json

Reference-quality terms (physlib.terms.REF_A52):
  dup_stamp   1 if another outline (any source: WFIGS daily perimeters copy the ODA time field) carries the same time stamp (within 0.05 h) with an area
              differing by more than 10 %: the time field is then an edit/publish time, not when the shape was mapped.
  non_mono    1 if the outline's area is more than 10 % below an earlier-stamped outline's area (any source):
              a fire's burned area cannot shrink.
  ln_hours    ln(hours since ignition): the growth-rate term A36 named as a lead and nobody tested.
Search: Gaussian code length of y = ln(model area / observed area) per outline, fire offsets always in, each term
added alone, two-part code (0.5 log2 n bits per parameter). Checks: planted (the fitted dup_stamp effect removed, +0.8 planted; must be named,
refit within 30 %), noise twin (dup_stamp shuffled within fire must not be named).
"""
import json, math, sys, random
from pathlib import Path

TOL = 0.10


def rows_from(results):
    R = Path(results); out = []
    s = json.load(open(R / "a34/seed_spread_m4_e0_ens8.json"))
    for fire, f in s["fires"].items():
        for p in f["cand"]["perimeters"]:
            if p["after_window"]:
                continue
            out.append(dict(fire=fire, set="calibration", source=p["source"], hours=p["hours"],
                            obs=p["observed_km2"], model=p["ratio_ens"] * p["observed_km2"]))
    for fire in ["almeda_2020", "eaton_2025", "palisades_2025", "smokehouse_creek_2024", "lahaina_2023"]:
        d = json.load(open(R / f"a38/score/{fire}.json"))
        for w in d["window"]:
            out.append(dict(fire=fire, set="spent blind", source=w["source"], field=w.get("time_field"),
                            hours=w["hours"], obs=w["observed_km2"], model=w["model_km2_mean"]))
        g = d.get("g3_outline") or {}
        for r in out:
            if r["fire"] == fire and abs(r["hours"] - g.get("hours", -9)) < 0.01 and abs(r["obs"] - g.get("observed_km2", -9)) < 0.01:
                r["scored"] = True
    return out


def flag(rows):
    for r in rows:
        same = [q for q in rows if q is not r and q["fire"] == r["fire"] and abs(q["hours"] - r["hours"]) < 0.05]
        r["dup_stamp"] = int(any(abs(math.log(q["obs"] / r["obs"])) > math.log(1 + TOL) for q in same))
        earlier = [q for q in rows if q["fire"] == r["fire"] and q["hours"] < r["hours"] - 0.05]
        r["non_mono"] = int(any(r["obs"] < q["obs"] / (1 + TOL) for q in earlier))
        r["ln_hours"] = math.log(max(r["hours"], 0.1))
        r["y"] = math.log(r["model"] / r["obs"])
    return rows


def ols(X, y):
    import numpy as np
    X = np.asarray(X, float); y = np.asarray(y, float)
    b, *_ = np.linalg.lstsq(X, y, rcond=None); r = y - X @ b
    return b, float(r @ r)


def bits(rows, term, ykey="y"):
    import numpy as np
    fires = sorted({r["fire"] for r in rows}); n = len(rows)
    X = [[1.0 if r["fire"] == f else 0.0 for f in fires] + ([r[term]] if term else []) for r in rows]
    b, rss = ols(X, [r[ykey] for r in rows]); k = len(X[0])
    s2 = max(rss / n, 1e-4)
    L = 0.5 * n * math.log2(2 * math.pi * math.e * s2) + 0.5 * k * math.log2(n)
    return L, (float(b[-1]) if term else None)


def search(rows, ykey="y"):
    base, _ = bits(rows, None, ykey); out = {}
    for t in ["dup_stamp", "non_mono", "ln_hours"]:
        L, coef = bits(rows, t, ykey); out[t] = dict(saved_bits=round(base - L, 2), coef=round(coef, 3), named=base - L > 0)
    return base, out


def main():
    res = sys.argv[1]; outp = sys.argv[sys.argv.index("--out") + 1]
    rows = flag(rows_from(res))
    base, real = search(rows)
    # planted: remove the fitted dup_stamp effect, then plant +0.8; the search must name it and refit within 30 %
    b_real = real["dup_stamp"]["coef"]
    for r in rows: r["y_pl"] = r["y"] - b_real * r["dup_stamp"] + 0.8 * r["dup_stamp"]
    _, pl = search(rows, "y_pl")
    pl_ok = pl["dup_stamp"]["named"] and abs(pl["dup_stamp"]["coef"] - 0.8) < 0.3 * 0.8
    # noise twin: shuffle dup_stamp within fire, 19 times
    rnd = random.Random(20261206); named = 0
    for i in range(19):
        sh = [dict(r) for r in rows]
        for f in {r["fire"] for r in sh}:
            idx = [j for j, r in enumerate(sh) if r["fire"] == f]; v = [sh[j]["dup_stamp"] for j in idx]; rnd.shuffle(v)
            for j, x in zip(idx, v): sh[j]["dup_stamp"] = x
        named += search(sh)[1]["dup_stamp"]["saved_bits"] >= real["dup_stamp"]["saved_bits"]
    clean = [r for r in rows if not r["dup_stamp"] and not r["non_mono"]]
    base_c, clean_s = search(clean) if len({r['fire'] for r in clean}) > 1 else (None, {})
    per_fire = {}
    for f in sorted({r["fire"] for r in rows}):
        rs = [r for r in rows if r["fire"] == f]; cs = [r for r in rs if not r["dup_stamp"] and not r["non_mono"]]
        sc = [r for r in rs if r.get("scored")]
        per_fire[f] = dict(set=rs[0]["set"], outlines=len(rs), flagged=len(rs) - len(cs),
                           ratio_range=[round(min(math.exp(r["y"]) for r in rs), 2), round(max(math.exp(r["y"]) for r in rs), 2)],
                           clean_ratios=[(r["hours"], round(math.exp(r["y"]), 2)) for r in cs],
                           scored_ratio=(round(math.exp(sc[0]["y"]), 2) if sc else None),
                           scored_flagged=(bool(sc[0]["dup_stamp"] or sc[0]["non_mono"]) if sc else None))
    signs = {}
    for f in sorted({r["fire"] for r in clean}):
        cs = sorted([r for r in clean if r["fire"] == f], key=lambda r: r["hours"])
        if len(cs) >= 2 and cs[-1]["hours"] > cs[0]["hours"]:
            signs[f] = round((cs[-1]["y"] - cs[0]["y"]) / (cs[-1]["ln_hours"] - cs[0]["ln_hours"]), 3)
    out = dict(growth_slope_per_fire_clean=signs, protocol="gridzip-lab PROTOCOL-FIRE A52 step 0", tol=TOL, n=len(rows), base_bits=round(base, 2),
               search=real, planted=dict(result=pl["dup_stamp"], passes=bool(pl_ok)),
               noise_twin=dict(shuffles=19, as_good_or_better=named, passes=named <= 1),
               clean_only=dict(n=len(clean), search=clean_s), per_fire=per_fire, rows=rows)
    Path(outp).parent.mkdir(parents=True, exist_ok=True); json.dump(out, open(outp, "w"), indent=1)
    print(json.dumps({k: v for k, v in out.items() if k != "rows"}, indent=1))


if __name__ == "__main__":
    main()

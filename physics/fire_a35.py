"""PROTOCOL-FIRE amendment A35, compressor first: loss given arrival on the four M4 8-seed runs.

python physics/fire_a35.py <name>=<house table.npz> [...] [--out results/physics/fire_a35.json]

House tables come from FireSim scripts/house_table.py. Table T3r: 300 m blocks with at least 5 scored houses that the
model reaches (p > 0 in any seed); y = observed destroyed share minus modelled share over those houses (M4 has no
survival once a house lights, so y is the loss-given-arrival error plus the reach error inside the block). Terms, block
means of per-house values: building_density (bld100), house_canopy (cc30), house_flame (ln flame length in the hour the
house lit), house_embers (ln(1 + embers landing there in that hour)), wildland_edge (ln(30 m + distance to wildland
fuel)). Each fire's mean error is taken out and reported as its level. Planted check first (each of the five groups,
and a noise-only twin), then the pooled search with 3 km block bootstrap and block-shuffled null, every fire alone, and
leave one fire out: each named term, alone, fitted on three fires and coded on the fourth. Written fresh.
"""
import json, sys, time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "physics"))
from physlib import engine as E, guards as Q, terms as T            # noqa: E402
from fire_real import block_shuffle, block_null, groups_of          # noqa: E402

G = E.Grid(0.05, -2.0, 2.0)
KEYS = {"houses": ("building_density", "bld100"), "housecanopy": ("house_canopy", "cc30"), "houseflame": ("house_flame", "lnflame"),
        "houseember": ("house_embers", "lnember"), "wildedge": ("wildland_edge", "lnwild")}


def blocks(path):
    d = np.load(path, allow_pickle=False); meta = json.loads(str(d["meta"]))
    r = d["p"] > 0
    v = dict(bld100=d["bld100"][r], cc30=d["cc30"][r], lnflame=np.log(np.maximum(np.nan_to_num(d["flame"][r], nan=0.0), 0.1)),
             lnember=np.log1p(np.nan_to_num(d["embers"][r], nan=0.0)), lnwild=np.log(30.0 + d["wild_d"][r]))
    lab, p, blk, b3 = d["label"][r].astype(float), d["p"][r], d["blk"][r], d["blk3"][r]
    ids, inv = np.unique(blk, return_inverse=True); n = np.bincount(inv); ok = n >= 5
    m = lambda a: (np.bincount(inv, a) / n)[ok]
    first = np.full(len(ids), -1); first[inv[::-1]] = b3[::-1]
    ctx = {k: m(a) for k, a in v.items()}
    return ctx, m(lab) - m(p), first[ok], dict(meta, reached=int(r.sum()), blocks=int(ok.sum()), houses_in_blocks=int(n[ok].sum()),
                                               lost_share_reached=float(lab.mean()), mod_share_reached=float(p.mean()))


def pool(fires):
    parts = [blocks(p) for p in fires.values()]; names = list(fires)
    ctx = {k: np.concatenate([c[k] for c, _, _, _ in parts]) for k in parts[0][0]}
    fid = np.concatenate([np.full(len(y), i) for i, (_, y, _, _) in enumerate(parts)])
    y = np.concatenate([y for _, y, _, _ in parts]); blk = np.concatenate([b + 10 ** 7 * i for i, (_, _, b, _) in enumerate(parts)])
    level = {n: float(y[fid == i].mean()) for i, n in enumerate(names)}; spread = {n: float(y[fid == i].std()) for i, n in enumerate(names)}
    for i in range(len(names)): y[fid == i] -= y[fid == i].mean()
    return ctx, y, fid, blk, level, spread, {n: m for n, (_, _, _, m) in zip(names, parts)}


def planted(ctx, y, blk, seed=0):
    rng = np.random.default_rng(seed); n = len(y); built = E.assemble(T.FIRE, ctx, n); L = E.library_info(built)
    by = {b.name: b for b in built}; out = {}
    w, _, _ = E.search(built, block_shuffle(y, blk, rng), G, library_size=L, robust=True)
    out["noise_only"] = {"named": w["terms"], "pass": not w["terms"]}
    for grp, (name, _) in KEYS.items():
        if name not in by: out[grp] = {"planted": name, "skipped": "term not built"}; continue
        col = by[name].cols[:, 0]; col = col - col.mean()
        if col.std() < 1e-12: out[grp] = {"planted": name, "skipped": "constant"}; continue
        yp = 0.5 * y.std() * col / col.std() + block_shuffle(y, blk, rng)
        w, _, _ = E.search(built, yp, G, library_size=L, robust=True); got = groups_of(w["terms"])
        out[grp] = {"planted": name, "named": w["terms"], "pass": grp in got, "extra_groups": [k for k in got if k != grp]}
    return out


def lofo(ctx, y, fid, names, terms):
    built = E.assemble(T.FIRE, ctx, len(y)); L = E.library_info(built); by = {b.name for b in built}; out = {}
    for t in terms:
        if t not in by: continue
        rows = []
        for i, n in enumerate(names):
            h = E.holdout(built, [t], y, G, np.where(fid != i)[0], np.where(fid == i)[0], L)
            rows.append(dict(test=n, **h))
        out[t] = {"folds": rows, "transfers_in": sum(r["transfers"] for r in rows)}
    return out


def main():
    args = [a for a in sys.argv[1:] if "=" in a and not a.startswith("--")]
    outp = Path(sys.argv[sys.argv.index("--out") + 1]) if "--out" in sys.argv else ROOT / "results" / "physics" / "fire_a35.json"
    fires = {a.split("=", 1)[0]: a.split("=", 1)[1] for a in args}; names = list(fires); t0 = time.time()
    ctx, y, fid, blk, level, spread, meta = pool(fires)
    out = {"protocol": "PROTOCOL-FIRE A35", "table": "T3r", "tables": meta, "n": int(len(y)), "n_by_fire": {n: int((fid == i).sum()) for i, n in enumerate(names)},
           "level": level, "spread": spread}
    out["planted"] = planted(ctx, y, blk)
    folds = [(f"fit the others, test {names[i]}", np.where(fid != i)[0], np.where(fid == i)[0]) for i in range(len(names))]
    res = Q.analyse(T.FIRE, ctx, y, G, grammar=False, folds=folds, groups=blk, bootstrap_B=30, null_N=0, name="T3r", blocks=None, neighbour=False)
    nb = block_null(res, y, blk, G)
    gd = res["guards"]
    out.update(winner=res["winner"]["terms"], coef=res["winner"]["coef"], bits_saved_per_reading=res["bits_saved_per_reading"],
               sd_before=res["sd_before"], sd_after=res["sd_after"], holdout=res["holdout"], ranked=res["ranked"][:6],
               verdict=Q.verdict(res), bootstrap=gd.get("bootstrap"), lookalikes=gd.get("lookalikes"),
               null_bits_saved={"max": max(nb), "mean": float(np.mean(nb)), "all": nb}, library=res["library"])
    per = {}
    for i, n in enumerate(names):
        ii = np.where(fid == i)[0]
        if len(ii) >= 40:
            r1 = E.run_case(T.FIRE, {k: v[ii] for k, v in ctx.items()}, y[ii], G, robust=True, name=f"T3r {n}")
            per[n] = {"winner": r1["winner"]["terms"], "coef": r1["winner"]["coef"], "bits_saved_per_reading": r1["bits_saved_per_reading"],
                      "sd_before": r1["sd_before"], "sd_after": r1["sd_after"]}
        else:
            per[n] = {"skipped": f"{len(ii)} blocks, fewer than 40"}
    out["each_fire_alone"] = per
    every = sorted({t for t in out["winner"]} | {t for v in per.values() for t in v.get("winner", [])} | {v[0] for v in KEYS.values()})
    out["leave_one_fire_out"] = lofo(ctx, y, fid, names, every)
    sel = (gd.get("bootstrap") or {}).get("selected", {}); find = {}
    for tn in out["winner"]:
        grp = groups_of([tn])[0]; pl = out["planted"].get(grp, {})
        f = {"group": grp, "transfers_in": out["leave_one_fire_out"].get(tn, {}).get("transfers_in"), "bootstrap_share": sel.get(grp, sel.get(tn)),
             "beats_every_null": out["bits_saved_per_reading"] > max(nb), "planted_check": pl.get("pass")}
        f["named"] = bool((f["bootstrap_share"] or 0) >= 0.5 and f["beats_every_null"] and f["planted_check"] is not False and out["planted"]["noise_only"]["pass"])
        f["transfers_3_of_4"] = (f["transfers_in"] or 0) >= 3
        find[tn] = f
    out["rules"] = find; out["seconds"] = round(time.time() - t0, 1)
    outp.parent.mkdir(parents=True, exist_ok=True)
    outp.write_text(json.dumps(out, indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o)))
    print(json.dumps({k: out[k] for k in ("n_by_fire", "level", "winner", "coef", "bits_saved_per_reading", "rules", "each_fire_alone")}, indent=1, default=str))
    print("planted", {k: v.get("pass") for k, v in out["planted"].items()})
    print("lofo", {k: v["transfers_in"] for k, v in out["leave_one_fire_out"].items()})
    print("null max", max(nb), "wrote", outp)


if __name__ == "__main__":
    main()

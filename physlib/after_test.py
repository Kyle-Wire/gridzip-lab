"""One command after every scored test (Protocol 56 section 5): what the misses say, in one page.

    python -m physlib.after_test <table.csv|.parquet> [--out DIR] [--perm 999]

Reads a residual table with its sidecar (physlib-residual-table/1; refuses TEST and SEALED as `residuals.load` does) and
writes <DIR>/<name>.after_test.json plus a short plain-words summary on stdout:

  1. size or shape: if the sidecar names obs and pred, is the miss mostly the model's pattern at the wrong size
     (`size.size_split`), and which inputs' effects are the wrong size (`size.response_ratio`, inputs one at a time)
  2. the lead gate on the miss (`residuals.gate`), and on the shape miss when a scale alone removes >= 25 % of it
  3. what is left in space: neighbour check (`scan.structure`) and the hot-spot scan (`topo.local_scan`) when the
     sidecar names coordinates

It never fits a fix and never opens held-out rows. A lead it prints is something for the model's thread to test.
"""
from __future__ import annotations

import argparse, json, pathlib, sys, tempfile, warnings

import numpy as np


def run(path, out=None, n_perm=999, seed=0):
    from physlib import residuals as R, size as Z, scan as S, topo as T
    import pandas as pd
    t = R.load(path); m = t.meta; res = dict(table=str(path), n=t.n, groups=int(len(set(t.groups))), dropped=t.dropped); lines = []
    d = R._read(path); d = d[d[m["y"]].notna()]
    if t.dropped.get("rows"): lines.append(f"{t.dropped['rows']} rows ({t.dropped['groups']} whole groups) had a missing input and were left out.")
    shape_path = None
    if m.get("obs") and m.get("pred"):
        cols = list(m["inputs"]); ok = d[cols].notna().all(axis=1); d = d[ok]
        ss = Z.size_split(d[m["obs"]].values, d[m["pred"]].values, d[m["groups"]].astype(str).values, seed=seed)
        shp = ss.pop("shape_miss"); res["size"] = ss
        lines.append(f"Size: the model's differences are {ss['sd_ratio']:.2f}x the measured ones (order r {ss['r']:.2f}); one scale alone "
                     f"would remove {100 * ss['size_share']:.0f} % of the squared miss.")
        X = {k: d[k].values for k in cols if k not in t.uses_obs}
        rr = Z.response_ratio(d[m["obs"]].values, d[m["pred"]].values, X, d[m["groups"]].astype(str).values, seed=seed)["inputs"]
        res["response_ratio"] = rr
        bad = [(k, v) for k, v in rr.items() if v["ratio"] is not None and v["verdict"] != "right size"]
        for k, v in sorted(bad, key=lambda kv: -abs(np.log(abs(kv[1]["ratio"]) + 1e-9)))[:5]:
            lines.append(f"  {k}: model effect {v['ratio']:+.2f}x the measured one (90 % {v['lo']:+.2f} to {v['hi']:+.2f}), {v['verdict']}.")
        if ss["size_share"] >= 0.25:
            e = d.copy(); gg = d[m["groups"]].astype(str)
            e["_obs_anom"] = d[m["obs"]] - d.groupby(gg)[m["obs"]].transform("mean")             # anomalies, as size_split uses
            e["_scaled"] = e["_obs_anom"].values + shp; e["_shape_miss"] = shp
            meta = dict(m, y="_shape_miss", obs="_obs_anom", pred="_scaled", y_def="model anomaly x best single scale minus measured anomaly (after_test)")
            shape_path = pathlib.Path(tempfile.mkdtemp()) / "shape.csv"; R.write(e, meta, shape_path)
    for name, p in (("miss", path), ("shape miss", shape_path)):
        if p is None: continue
        with warnings.catch_warnings():
            warnings.simplefilter("ignore"); g = R.gate(R.load(p), n_perm=n_perm, seed=seed)
        res[f"gate/{name}"] = g
        leads = ", ".join(f"{k} (rho {g['inputs'][k]['rho']:+.2f}, buys {g['inputs'][k]['gain']:.3g})" for k in g["leads"]) or "none"
        lines.append(f"Gate on the {name}: leads {leads}; planted power {g['planted_power']:.2f}." + (f" {g['note']}" if g.get("note") else ""))
    if t.coords is not None:
        st = S.structure(t.y, t.coords, groups=t.groups, n_perm=n_perm, seed=seed).get("neighbour")
        ls = T.local_scan(t.y, t.coords, t.groups, n_perm=n_perm, seed=seed)
        res["space"] = dict(neighbour=st, hot_spot_scan=ls)
        lines.append(f"Space: neighbour check p {st['p']:.3f} (Moran {st['moran_I']:+.2f}); hot-spot scan p {ls['fam_p']:.3f}.")
    res["summary"] = lines
    if out:
        o = pathlib.Path(out); o.mkdir(parents=True, exist_ok=True)
        (o / (pathlib.Path(path).stem + ".after_test.json")).write_text(json.dumps(res, indent=1, default=float))
    return res


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0]); ap.add_argument("table"); ap.add_argument("--out"); ap.add_argument("--perm", type=int, default=999)
    a = ap.parse_args(argv); r = run(a.table, a.out, a.perm)
    print("\n".join(r["summary"]))


if __name__ == "__main__":
    main()

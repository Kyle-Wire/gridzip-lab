"""Residual tables: the one form in which an engine hands its errors to the compressor (10 Dec 2026).

A residual table is a plain table (CSV or Parquet), one row per scored point, plus a sidecar `<name>.meta.json`.
Engines write it from their own validation code (their own writer: ideas travel between this repo and the engines,
source code does not). This module is the reader, the checker and the lead gate on the gridzip-lab side.

meta.json (schema "physlib-residual-table/1"):
  engine, commit, run        what produced the rows
  bucket                     "DEV" | "TEST" | "SEALED" | "SANDBOX": load() refuses TEST and SEALED unless allow_held_out=True
  y                          column holding the residual; y_def says the sign in words ("model minus observed"); unit
  obs, pred                  optional columns with the measurement and the model value
  groups                     column naming the independent unit (event, city, fire, gauge, storm): REQUIRED
  coords                     optional [x, y] columns (any projected or lat/lon pair) for per-pixel tables
  order                      optional column giving time or raster order inside a group (serial data)
  inputs                     {column: {"unit": .., "meaning": .., "uses_obs": bool, "cap": number or null}}
                             uses_obs = the column was built from the measurement itself; such inputs can be shown
                             but never forecast a gain or become a lead (Protocol 38C, the G13 miss)
  bar                        optional: the smallest gain in typical miss that matters to the engine's thread
"""
from __future__ import annotations
import json, pathlib
from dataclasses import dataclass, field
import numpy as np

SCHEMA = "physlib-residual-table/1"; HELD_OUT = ("TEST", "SEALED")


@dataclass
class ResidualTable:
    y: np.ndarray; X: dict; groups: np.ndarray; meta: dict; coords: np.ndarray | None = None; order: np.ndarray | None = None
    uses_obs: set = field(default_factory=set); dropped: dict = field(default_factory=dict)

    @property
    def n(self): return len(self.y)


def _read(path):
    import pandas as pd
    p = pathlib.Path(path); return pd.read_parquet(p) if p.suffix == ".parquet" else pd.read_csv(p)


def meta_path(path): p = pathlib.Path(path); return p.with_name(p.stem + ".meta.json")


def check(path):
    """Problems with a table and its sidecar, as a list of plain sentences (empty = fine)."""
    out = []; mp = meta_path(path)
    if not mp.exists(): return [f"no sidecar {mp.name}"]
    m = json.loads(mp.read_text()); d = _read(path)
    if m.get("schema") != SCHEMA: out.append(f"schema is {m.get('schema')!r}, expected {SCHEMA!r}")
    for k in ("engine", "commit", "bucket", "y", "y_def", "unit", "groups", "inputs"):
        if not m.get(k) and m.get(k) != {}: out.append(f"meta is missing '{k}'")
    if m.get("bucket") not in ("DEV", "SANDBOX") + HELD_OUT: out.append(f"bucket {m.get('bucket')!r} is not DEV, TEST, SEALED or SANDBOX")
    cols = [m.get("y"), m.get("groups")] + list(m.get("inputs") or {}) + list(m.get("coords") or []) + [c for c in (m.get("obs"), m.get("pred"), m.get("order")) if c]
    for c in cols:
        if c and c not in d.columns: out.append(f"column '{c}' named in meta is not in the table")
    if out: return out
    y = d[m["y"]].astype(float)
    if y.notna().sum() < 8: out.append("fewer than 8 rows with a residual")
    if d[m["groups"]].nunique() < 2: out.append("only one group: nothing can be tested between independent units")
    for c, spec in m["inputs"].items():
        if "uses_obs" not in spec: out.append(f"input '{c}' does not say uses_obs")
        if d[c].astype(float).std() == 0: out.append(f"input '{c}' is constant")
    if m.get("obs") and m.get("pred"):
        r = (d[m["pred"]] - d[m["obs"]]).astype(float); ok = y.notna() & r.notna()
        if ok.sum() and not (np.allclose(y[ok], r[ok], atol=1e-6) or np.allclose(y[ok], -r[ok], atol=1e-6) or "ln" in str(m.get("y_def", "")) or "log" in str(m.get("y_def", ""))):
            out.append("y is neither pred minus obs nor obs minus pred (say so in y_def if it is a log ratio)")
    return out


def load(path, allow_held_out=False):
    m = json.loads(meta_path(path).read_text())
    if m.get("bucket") in HELD_OUT and not allow_held_out: raise PermissionError(f"{pathlib.Path(path).name} is a {m['bucket']} table: not read without allow_held_out=True (one look per cycle)")
    bad = check(path)
    if bad: raise ValueError("; ".join(bad))
    d = _read(path); d = d[d[m["y"]].notna()].reset_index(drop=True); cols = list(m["inputs"]); ok = d[cols].notna().all(axis=1).values
    g0 = d[m["groups"]].astype(str).nunique(); d = d[ok].reset_index(drop=True); lost = int((~ok).sum())
    dropped = dict(rows=lost, groups=int(g0 - d[m["groups"]].astype(str).nunique()))      # P56 W2: say what was lost
    if lost:
        import warnings; warnings.warn(f"{pathlib.Path(path).name}: {lost} rows ({dropped['groups']} whole groups) dropped for a missing input")
    return ResidualTable(dropped=dropped, y=d[m["y"]].values.astype(float), X={c: d[c].values.astype(float) for c in cols}, groups=d[m["groups"]].astype(str).values, meta=m,
                         coords=d[list(m["coords"])].values.astype(float) if m.get("coords") else None, order=d[m["order"]].values if m.get("order") else None,
                         uses_obs={c for c, s in m["inputs"].items() if s.get("uses_obs")})


def write(df, meta, path):
    """Writer for tables made inside gridzip-lab (sandboxes, re-cuts). Engines write their own."""
    p = pathlib.Path(path); meta = dict(schema=SCHEMA, **{k: v for k, v in meta.items() if k != "schema"})
    df.to_parquet(p, index=False) if p.suffix == ".parquet" else df.to_csv(p, index=False); meta_path(p).write_text(json.dumps(meta, indent=1)); bad = check(p)
    if bad: raise ValueError("; ".join(bad))
    return p


def gate(t: ResidualTable, bar=None, n_perm=999, seed=0, tiles=36, planted=True):
    """The lead gate (Protocol 37 + 38C), the default for every new residual claim.

    An input becomes a lead only if (1) it is not built from the measurement, (2) its group-aware family p is at most
    0.05 (per-pixel tables are cut into rotated map tiles first), and (3) the forecast gain in typical miss, capped at the
    input's physical limit when one is given, reaches the bar (default 10 % of the typical miss).
    planted=True also reports whether this table could have seen an effect of rank correlation about 0.3 at all.
    """
    from physlib import causal as C, scan as S
    y, X, g, order, shift, tiled = t.y, t.X, t.groups, t.order, t.order is not None, False
    if t.coords is not None and t.n / max(len(set(g)), 1) >= 2 * tiles * tiles / 9:      # per-pixel table: neighbours are not independent
        y, X, g, order, _ = C.blocked(t.y, t.X, t.groups, t.coords, per_group=tiles); shift = True; tiled = True
    typ = C._typ(y); bar = bar if bar is not None else t.meta.get("bar") or 0.10 * typ; sc = S.screen(y, X, g, n_perm=n_perm, seed=seed, order=order, shift=shift)["signals"]; out = {}
    for k in X:
        r = dict(rho=sc[k]["rho"], fam_p=sc[k]["fam_p"], uses_obs=k in t.uses_obs)
        if r["uses_obs"]: r["status"] = "built from the measurement: shown, never a lead"
        elif r["fam_p"] > 0.05: r["status"] = "not found"
        else:
            cap = t.meta["inputs"][k].get("cap"); gf = C.gain_forecast(y, X[k], g, cap=cap, n_boot=300, seed=seed); r.update(gain=gf["gain"], lo=gf["lo"], hi=gf["hi"])
            r["status"] = "LEAD" if gf["gain"] >= bar else "real but small: fixing it buys less than the bar"
        out[k] = r
    res = dict(n=len(y), groups=int(len(set(g))), dropped=t.dropped, tiled=tiled, typical=typ, bar=float(bar), inputs=out, leads=[k for k, r in out.items() if r["status"] == "LEAD"])
    if planted:
        rng = np.random.default_rng(seed + 1); c, G = S._codes(g, len(y)); el = [k for k in X if k not in t.uses_obs and np.std(X[k]) > 0]; hits = tot = 0
        for k in (el if len(el) <= 3 else list(rng.choice(el, 3, replace=False))):
            for _ in range(4):
                base = S.surrogate(rng, y, c, G, order, shift); z = (X[k] - X[k].mean()) / X[k].std(); yp = base + 0.31 * base.std() * z          # rho about 0.3
                hits += S.screen(yp, {k: X[k]}, g, n_perm=199, seed=int(rng.integers(1 << 30)), order=order, shift=shift)["signals"][k]["fam_p"] <= 0.05; tot += 1
        res["planted_power"] = hits / tot if tot else None
        res["note"] = None if not tot or hits / tot >= 0.6 else "this table would miss a moderate effect more often than not: 'not found' here is weak evidence; add independent groups"
    return res

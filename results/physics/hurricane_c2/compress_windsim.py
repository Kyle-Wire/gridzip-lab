"""Hurricane cycle 2, phase 0 (triage): compressor over the whole model, DEV data only (pipeline v1.0, rule 10).

  python -m c2.compress tables   out/c2_tables.pkl: error tables with inputs (I1 intensity 2018-21 on r8 fields,
                                 I2 intensity v1 2023-25 on r8 fields, T1 track 2018-21 joined to intensity)
  python -m c2.compress run      gridzip-lab physlib scan.screen / interactions / structure / ceiling,
                                 causal.bma / gain_forecast per table -> out/c2_compress.json

Every season here is spent: 2018-21 (practice, read many times), 2023-25 (Test 2 for tracks, T2 for intensity).
No 2026 value (TEST, one look left) and no East Pacific value (SEALED) is read.
"""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
GZ = Path(os.environ.get("GRIDZIP", HERE.parents[2] / "gridzip-lab"))
sys.path.insert(0, str(GZ))
O = HERE.parent / "out"
LEADS = (24, 48, 72)


def _guard(years):
    y = set(int(v) for v in years)
    assert not (y & {2026}), "2026 is TEST"
    return y


def tables():
    c = pd.read_pickle(O / "i_cases.pkl.gz"); c["t0"] = pd.to_datetime(c.t0)
    mp = json.load(open(O / "i_empirical_mpi.json"))
    k = pd.read_csv(O / "i_fmenv_r8_cases.csv", parse_dates=["t0"]); k["year"] = k.t0.dt.year
    _guard(k.year)
    k = k[k.lead.isin(LEADS)]
    d = k.merge(c.drop(columns=["v0", "vL"]), on=["id", "t0", "lead"], how="left", suffixes=("", "_c"))
    import intensity as I
    d["mpi_pp"] = I.emp_mpi(d.sst_pp, mp)
    # RI probability from the cycle-1 RI index (trained 1982-2017), attached per start
    try:
        from c1.ri_aid import ri_probs
        pr, _ = ri_probs(); pr["t0"] = pd.to_datetime(pr.t0)
        d = d.merge(pr[["id", "t0", "p"]].rename(columns={"p": "ri_prob"}), on=["id", "t0"], how="left")
    except Exception as e:  # noqa: BLE001
        print("ri_probs unavailable:", e); d["ri_prob"] = np.nan
    # track error at the same start and lead (r8 + T-fix) and storm size
    r = pd.read_pickle(O / "c1_rows.pkl"); r["t0"] = pd.to_datetime(r.t0)
    d = d.merge(r[["id", "t0", "lead", "err", "r34", "along", "cross", "lost"]], on=["id", "t0", "lead"], how="left")
    d["y"] = d.vL - d.own_r8                                           # + = model too weak
    I1 = pd.DataFrame(dict(
        y=d.y, group=d.id, lead_h=d.lead, start_wind=d.v0, last12h_change=d.dv12, start_lat=d.lat, storm_speed=d.speed,
        start_pressure=d.p0, shear_start=d.shr_0, shear_path=d.shr_pp, midlevel_rh=d.rhmd_pp, lowlevel_rh=d.rhlo_pp,
        sst_path=d.sst_pp, room_to_grow=d.mpi_pp - d.v0, outflow_div200=d.d200_pp, vort850=d.z850_pp,
        outflow_temp200=d.t200_pp, upper_wind200=d.u200_pp, land_share=d.lnd_pp, dist_land=d.dtl_pp,
        ri_prob=d.ri_prob, model_change=d.own_r8 - d.v0, track_err=d.err, size_r34=d.r34,
        nhc_minus_model=d.OFCL - d.own_r8, t0=d.t0, obs_change=d.vL - d.v0))
    I1.attrs["what"] = "real minus forecast peak wind (kt), v0 intensity on our own r8 fields, Atlantic 2018-21"
    # I2: v1 on r8 fields, 2023-25 (T2), with inner core (IR) and ocean inputs
    t = pd.read_csv(O / "v1_test_t2_cases.csv", parse_dates=["t0"]); t = t[t.lead.isin(LEADS)]; _guard(t.year)
    I2 = pd.DataFrame(dict(
        y=t.vL - t.m1, group=t.id, lead_h=t.lead, start_wind=t.v0, model_change=t.m1 - t.v0,
        ir_inner_cold=t.ir_in_0, ir_min_temp=t.ir_min_0, ir_asym=t.ir_asym_0, ir_eye=t.ir_eye_0, ir_12h_change=t.ir_d12_0,
        ir_cold50=t.ir_cold50_0, ir_std=t.ir_std_0, ohc_start=t.ohc26_0, ohc_path=t.ohc26_pp, depth26_path=t.d26_pp,
        t100_gap=t.t100gap_pp, t0=t.t0, obs_change=t.vL - t.v0))
    I2.attrs["what"] = "real minus forecast peak wind (kt), v1 on our own r8 fields, Atlantic 2023-25"
    pd.to_pickle({"I1": I1, "I2": I2}, O / "c2_tables.pkl")
    for n, T in (("I1", I1), ("I2", I2)):
        print(n, len(T), "rows", T.group.nunique(), "storms", "MAE", round(T.y.abs().mean(), 2), "bias", round(T.y.mean(), 2))


def _run_one(T, name, scan, causal, markers=("nhc_minus_model", "obs_change", "track_err")):
    T = T.copy()
    out = {"n": len(T), "storms": int(T.group.nunique()), "mae": float(T.y.abs().mean()), "bias": float(T.y.mean()),
           "typical": float(T.y.abs().median()), "by_lead": {}}
    for L in LEADS:
        s = T[T.lead_h == L]
        out["by_lead"][L] = dict(n=len(s), mae=float(s.y.abs().mean()), bias=float(s.y.mean()))
    # share of the 72 h squared error in fast strengtheners (real change >= 30 kt in 24 h scaled by lead)
    s72 = T[T.lead_h == 72]
    fast = s72.obs_change >= 45
    out["fast72"] = dict(share_cases=float(fast.mean()), share_sq_err=float((s72.y[fast] ** 2).sum() / (s72.y ** 2).sum()),
                         bias_fast=float(s72.y[fast].mean()), bias_rest=float(s72.y[~fast].mean()))
    X = T.drop(columns=["y", "group", "t0", "obs_change"]).astype(float)
    X = X.loc[:, X.notna().mean() > 0.8]
    keep = X.notna().all(1); X = X[keep].reset_index(drop=True); y = T.y[keep].to_numpy(); g = T.group[keep].astype(str).to_numpy()
    order = (T.t0[keep] - T.t0.min()).dt.total_seconds().to_numpy()
    out["n_used"] = int(keep.sum())
    cause = X.drop(columns=[m for m in markers if m in X])
    out["screen"] = scan.screen(y, X, groups=g, n_perm=499, seed=0)["signals"]
    out["bma"] = causal.bma(y, cause, groups=g, max_size=3, top=12)
    out["ceiling"] = scan.ceiling(y, cause, groups=g, seed=0)
    out["ceiling_with_markers"] = scan.ceiling(y, X, groups=g, seed=0)
    out["structure"] = scan.structure(y, groups=g, time=order, n_perm=199, seed=0)
    pip = out["bma"].get("pip", {}) if isinstance(out["bma"], dict) else {}
    top = sorted(pip, key=lambda k: -pip[k])[:5] if pip else list(cause.columns[:5])
    out["gain"] = {k: causal.gain_forecast(y, X[k].to_numpy(), groups=g, n_boot=300, seed=0) for k in top}
    out["gain_markers"] = {m: causal.gain_forecast(y, X[m].to_numpy(), groups=g, n_boot=300, seed=0) for m in markers if m in X}
    try:
        out["interactions"] = scan.interactions(y, cause, groups=g, top=6, n_perm=199, seed=0)
    except Exception as e:  # noqa: BLE001
        out["interactions"] = str(e)
    return out


def run():
    from physlib import causal, scan
    tb = pd.read_pickle(O / "c2_tables.pkl"); res = {}
    for n, T in tb.items():
        print("==", n, flush=True); res[n] = _run_one(T, n, scan, causal)
        print(json.dumps({k: res[n][k] for k in ("n_used", "mae", "bias", "fast72")}, default=float))
    json.dump(res, open(O / "c2_compress.json", "w"), indent=1, default=lambda v: v.tolist() if hasattr(v, "tolist") else float(v))


if __name__ == "__main__":
    {"tables": tables, "run": run}[sys.argv[1]]()

"""Ground cycle 2 phase 0 (G4, insar_pipeline docs/CYCLE2_PLAN.md, 8 Dec 2026): PROTOCOL-26's station-miss search
with Seattle (BR4-A1, now DEV) added and two terms fixed before the run: the reading's stated 1-sigma (log) and the
share of bridged cells within 200 m. Copied from ground_triage26.py; only those changes.

    python -m physics.ground_triage27 [table|compress|all]

Reads the committed points tables (data/insar_m2/fix_rerun, insar_lv, insar_hou, insar_lb, insar_sf), writes
results/physics/ground_triage26.json. Report only: every site here is spent (DEV). Written fresh for SPARC / gridzip-lab.
"""
from __future__ import annotations

import json
import sys
from datetime import date
from pathlib import Path

import numpy as np

from physlib import engine as E
from physlib import guards as Q
from physlib.engine import Term

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/physics/ground_triage27.json"
SITES = {
    "Pawnee": "data/insar_m2/fix_rerun/v2_fix_points.npz",
    "Las Vegas": "data/insar_lv/br1_a_points.npz",
    "Houston": "data/insar_hou/br1_a_points.npz",
    "Long Beach": "data/insar_lb/br2_a_points.npz",
    "San Francisco": "data/insar_sf/br3_a_points.npz",
    "Seattle": "data/insar_br4/br4_a1_points.npz",
}
BAY = ("San Francisco", "Seattle")          # the bay rule grades within a piece; bridged cells count
SF_GNSS = ROOT / "data/insar_sf/br3_a_station_gnss.npz"
# A6 (extensometer) and an earlier thread's reading of a rooftop mount (FINDINGS-13 part K); not re-verified here.
MOUNT = {"NETP": 1, "UCSF": 1}
A6_OUT = {"NETP"}


def years(d):
    d0 = date(int(d[0][:4]), int(d[0][4:6]), int(d[0][6:]))
    return np.array([(date(int(s[:4]), int(s[4:6]), int(s[6:])) - d0).days / 365.25 for s in d])


def X_of(t): return np.column_stack([np.ones_like(t), t, np.sin(2 * np.pi * t), np.cos(2 * np.pi * t)])


def fit(t, y):
    m = np.isfinite(y)
    if m.sum() < 12: return None
    X = X_of(t[m]); b, *_ = np.linalg.lstsq(X, y[m], rcond=None); res = y[m] - X @ b
    return {"rate": b[1], "annual": float(np.hypot(b[2], b[3])), "rsd": E.robust_sd(res), "b": b, "m": m}


def saw_pattern(t, ministack, Y):
    """Scene sawtooth (Protocol 13 A5) from the points' residual medians: per-ministack ramps, orthogonal to [1,t,sin,cos]."""
    X = X_of(t); ok = np.all(np.isfinite(Y), axis=1); Y = Y[ok]
    B, *_ = np.linalg.lstsq(X, Y.T, rcond=None); med = np.median(Y.T - X @ B, axis=1)
    P = np.zeros_like(t)
    for k in np.unique(ministack):
        m = ministack == k
        if m.sum() < 2: continue
        A = np.column_stack([np.ones(m.sum()), t[m]]); b, *_ = np.linalg.lstsq(A, med[m], rcond=None)
        P[m] = t[m] * b[1] - (t[m] * b[1]).mean()
    return P - X @ np.linalg.lstsq(X, P, rcond=None)[0]


def km(lat0, lon0, lat, lon):
    return np.hypot((lat - lat0) * 111.2, (lon - lon0) * 111.2 * np.cos(np.radians(lat0)))


def load_site(name, path):
    z = np.load(ROOT / path, allow_pickle=True)
    st = [str(s) for s in z["stations"]]; t = years([str(d) for d in z["dates"]])
    R200 = z["station_radar_mean_200m_mm"].astype(float); G = z["station_gnss_los_mm"].astype(float)
    H = z["station_harness_radar_mm"].astype(float)
    # The graded statistic is the harness's (median of reliable cells within the protocol radius); San Francisco's
    # harness series exist only where the station was graded (TIBB), so the 200 m mean stands in there (stat="mean200").
    use_h = np.isfinite(H).sum(1) > 12
    R = np.where(use_h[:, None], H, R200)
    piece = ["0"] * len(st)
    if name == "San Francisco":
        g = np.load(SF_GNSS, allow_pickle=True)
        gi = {str(s): i for i, s in enumerate(g["sf_stations"])}
        G = np.stack([g["sf_gnss_los_mm"][gi[s]] for s in st]).astype(float)
        piece = [str(g["sf_piece"][gi[s]]) for s in st]
    elif "station_piece" in z.files:
        piece = [str(p) for p in z["station_piece"]]
    lat, lon, rate = z["lat"].astype(float), z["lon"].astype(float), z["rate_mm_yr"].astype(float)
    coh = z["temporal_coherence"].astype(float)
    br = z["bridged"].astype(bool) if "bridged" in z.files else np.zeros(len(rate), bool)
    rng = np.random.default_rng(26)
    pick = np.where(np.isfinite(rate) & ~br & ~z["within_2km_of_station"].astype(bool))[0]
    pick = rng.choice(pick, min(20000, len(pick)), replace=False)
    S = z["series_0p1mm"][pick].astype(float); S[S == -32767] = np.nan; S /= 10.0
    P = saw_pattern(t, z["ministack"].astype(int), S)
    rlat, rlon = [float(v) for v in z["reference_lat_lon"]]
    rows = []
    for i, s in enumerate(st):
        f = fit(t, R[i] - G[i]); fg = fit(t, G[i]); fr = fit(t, R[i]); f200 = fit(t, R200[i])
        if f is None:
            rows.append({"site": name, "station": s, "usable": False, "why": "no GNSS on the radar dates (bridged-out or none)"}); continue
        d = km(z["station_lat"][i], z["station_lon"][i], lat, lon)
        ok = np.isfinite(rate) & (~br if name not in BAY else True)   # SF: the bay rule grades within a piece
        in200, ann = ok & (d <= 0.2), ok & (d > 0.2) & (d <= 1.0)
        dres = (R[i] - G[i]) - X_of(t) @ f["b"]; m = np.isfinite(dres)
        saw = float(P[m] @ dres[m] / (P[m] @ P[m]))
        ssig = z["stated_sigma_mm_yr"].astype(float) if "stated_sigma_mm_yr" in z.files else np.full(len(rate), np.nan)
        near = np.isfinite(rate) & (d <= 0.2)
        sv = ssig[near][np.isfinite(ssig[near])]
        rows.append({"stated_log": float(np.log(np.median(sv))) if sv.size else np.nan,
                     "bridged_share": float(br[near].mean()) if near.any() else np.nan})
        rows[-1].update({"site": name, "station": s, "usable": True, "piece": piece[i], "r_raw": float(f["rate"]),
                     "lat": float(z["station_lat"][i]), "lon": float(z["station_lon"][i]),
                     "gnss_gap": 1 - float(np.isfinite(G[i]).mean()), "gnss_noise": fg["rsd"], "radar_noise": fr["rsd"],
                     "ring_sd": E.robust_sd(rate[in200]) if in200.sum() > 4 else np.nan,
                     "ring_signed": float(np.median(rate[in200]) - np.median(rate[ann])) if in200.sum() > 4 and ann.sum() > 4 else np.nan,
                     "low_coh": 1 - float(np.median(coh[in200])) if in200.sum() else np.nan,
                     "resid_annual": f["annual"], "ref_km": float(km(rlat, rlon, np.array([z["station_lat"][i]]), np.array([z["station_lon"][i]]))[0]),
                     "mount": MOUNT.get(s, 0), "saw": saw, "n200": int(in200.sum()),
                     "stat": "harness" if use_h[i] else "mean200", "stat_gap": abs(float(fr["rate"] - f200["rate"]))})
    for p in set(r.get("piece") for r in rows if r["usable"]):
        grp = [r for r in rows if r["usable"] and r["piece"] == p]
        med = float(np.median([r["r_raw"] for r in grp]))
        for r in grp: r["r"] = r["r_raw"] - med
    return rows


def va1(rows, exclude=()):
    """OPERA VA1 on station pairs (radar - GNSS double differences, mm/yr), within one piece; cross-piece = bridge row."""
    u = [r for r in rows if r["usable"] and r["station"] not in exclude]
    within, bridge = [], []
    for a in range(len(u)):
        for b in range(a + 1, len(u)):
            dd = u[a]["r_raw"] - u[b]["r_raw"]; dk = float(km(u[a]["lat"], u[a]["lon"], np.array([u[b]["lat"]]), np.array([u[b]["lon"]]))[0])
            rec = {"pair": f"{u[a]['station']}-{u[b]['station']}", "km": dk, "dd": dd}
            (within if u[a]["piece"] == u[b]["piece"] else bridge).append(rec)
    out = {}
    for lab, lo, hi in (("0-10", 0, 10), ("10-50", 10, 50)):
        v = [abs(p["dd"]) for p in within if lo <= p["km"] < hi]
        out[lab] = {"pairs": len(v), "under5": int(sum(x < 5 for x in v)), "share": (sum(x < 5 for x in v) / len(v)) if v else None}
    dd = np.array([p["dd"] for p in within])
    tested = [b for b in out.values() if b["pairs"]]
    return {"bins": out, "va1_pass": all(b["share"] >= 0.68 for b in tested) if tested else None,
            "rmse": float(np.sqrt(np.mean(dd ** 2))) if len(dd) else None, "n_pairs": len(within),
            "bridge": {"pairs": len(bridge), "under5": int(sum(abs(p["dd"]) < 5 for p in bridge))},
            "worst": sorted(within, key=lambda p: -abs(p["dd"]))[:4]}


from physlib.insar import INSAR_STATION_MAG as MAG_TERMS, INSAR_STATION_SIGNED as SIGNED_TERMS  # noqa: E402


from physlib.insar import _ts  # noqa: E402

NEW_TERMS = [_ts("stated_sigma", "b · log stated 1-sigma within 200 m", "the product says the reading is poor", "stated_log"),
             _ts("bridged_share", "b · share of bridged cells within 200 m", "the station sits on a bridged piece", "bridged_share")]


def compress(rows):
    u = [r for r in rows if r["usable"] and all(np.isfinite(r[k]) for k in ("ring_sd", "ring_signed", "low_coh", "stated_log", "bridged_share"))]
    rng = np.random.default_rng(2026)
    sites = sorted(set(r["site"] for r in u)); grp = np.array([sites.index(r["site"]) for r in u])
    ctx = {k: np.array([r[k] for r in u], float) for k in ("gnss_gap", "gnss_noise", "radar_noise", "ring_sd", "low_coh",
                                                            "resid_annual", "ref_km", "mount", "ring_signed", "saw", "stat_gap",
                                                            "stated_log", "bridged_share")}
    ctx["ring_contrast"] = np.abs(ctx["ring_signed"]); ctx["decoy_noise"] = rng.normal(size=len(u))
    site_off = Term("site_offset", "ground_station", "one offset per site", "decoy: a site-wide level", ("site",),
                    lambda c: np.eye(len(sites))[np.asarray(c["site"], int)][:, 1:], physics=False)
    ctx["site"] = grp
    out = {"n": len(u), "stations": [f"{r['site']}:{r['station']}" for r in u]}
    for lab, y, terms in (("2a_magnitude", np.abs([r["r"] for r in u]), MAG_TERMS + NEW_TERMS + [site_off]),
                          ("2b_signed", np.array([r["r"] for r in u]), SIGNED_TERMS + [site_off])):
        res = Q.analyse(terms, ctx, y, E.Grid(0.05, -60.0, 60.0), grammar=False, robust=True, groups=grp, bootstrap_B=30, null_N=19,
                        neighbour=False, name=lab, seed=26)
        pub = E.public(res); pub["verdict"] = Q.verdict(res)
        pub["corr"] = {k: float(np.corrcoef(ctx[k], y)[0, 1]) for k in ctx if k != "site" and np.std(ctx[k]) > 0}
        out[lab] = pub
    return out, u


def main(which="all"):
    rows = []
    for n, p in SITES.items(): rows += load_site(n, p)
    table = {}
    for n in SITES:
        rs = [r for r in rows if r["site"] == n]
        table[n] = {"as_fixed": va1(rs), "rules_now": va1(rs, exclude=A6_OUT)}
    res = {"protocol": "CYCLE2-G4", "stations": rows, "table": table}
    if which in ("compress", "all"):
        res["compressor"], _ = compress(rows)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(res, indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else float(o)))
    for n, v in table.items():
        a = v["rules_now"]
        print(f"{n:14s} VA1 {'pass' if a['va1_pass'] else 'FAIL' if a['va1_pass'] is False else '-':4s} "
              f"bins {a['bins']} rmse {a['rmse']:.2f} bridge {a['bridge']}")
    for r in rows:
        if r["usable"]:
            print(f"  {r['site']:13s} {r['station']} r {r['r']:+6.2f} gap {r['gnss_gap']:.2f} gn {r['gnss_noise']:.1f} "
                  f"rn {r['radar_noise']:.1f} ring {r['ring_signed']:+.2f} sd {r['ring_sd']:.2f} coh {1-r['low_coh']:.2f} "
                  f"ann {r['resid_annual']:.1f} saw {r['saw']:+.2f} n200 {r['n200']} {r['stat']} gap {r['stat_gap']:.2f}")
    if "compressor" in res:
        for lab in ("2a_magnitude", "2b_signed"):
            c = res["compressor"][lab]; g = c["guards"]
            print(lab, "winner", c["winner"]["terms"], "sd", round(c["sd_before"], 2), "->", round(c["sd_after"], 2),
                  "boot", g.get("bootstrap"), "null p", g.get("null_bits_saved", {}).get("p"), c["verdict"])


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "all")

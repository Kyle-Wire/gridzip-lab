"""Ground noise units check (answers the compressor's input-budget recommendation 1, gridzip-lab PR 59, 11 Dec 2026).

PR 59's input budget fed ground_triage26's `radar_noise` and `gnss_noise` to the Monte Carlo as rate sigmas in mm/yr.
Both are the robust scatter of ONE DATE's reading about a line + annual fit (mm per date), not a rate uncertainty.
This script turns each station's series into a rate uncertainty (mm/yr) three ways and redoes the budget:
  white  : scatter x sqrt((X'X)^-1)[rate]                (dates independent; a floor)
  ar1    : white x sqrt((1+rho)/(1-rho)), rho = lag-1 autocorrelation of the residuals (correlated dates)
  flicker: white x sqrt(n/2)^(1/2) ... not used; see Williams 2003 - we bound it with ar1 and a yearly block bootstrap
  block  : moving-block bootstrap of the residuals, blocks of ~1 year
The miss is InSAR minus GPS rate with each site's (piece's) median removed, as in PR 53/59. The expected mean square
of that miss under each sigma is found by simulation with the same median removal (it shrinks small sites).
Spent DEV data only; nothing here is a look.
"""
import json, sys
from pathlib import Path
import numpy as np
sys.path[:0] = [str(Path(__file__).resolve().parent), str(Path(__file__).resolve().parents[1])]
import ground_triage27 as T27

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/physics/ground_noise_units.json"
rng = np.random.default_rng(11)


def series(name, path):
    z = np.load(ROOT / path, allow_pickle=True)
    st = [str(s) for s in z["stations"]]; t = T27.years([str(d) for d in z["dates"]])
    R200 = z["station_radar_mean_200m_mm"].astype(float); G = z["station_gnss_los_mm"].astype(float)
    H = z["station_harness_radar_mm"].astype(float); use_h = np.isfinite(H).sum(1) > 12
    R = np.where(use_h[:, None], H, R200)
    if name == "San Francisco":
        g = np.load(T27.SF_GNSS, allow_pickle=True); gi = {str(s): i for i, s in enumerate(g["sf_stations"])}
        G = np.stack([g["sf_gnss_los_mm"][gi[s]] for s in st]).astype(float)
    return st, t, R, G


def rate_sigmas(t, y):
    m = np.isfinite(y)
    if m.sum() < 12: return None
    tt, yy = t[m], y[m]; X = T27.X_of(tt); b, *_ = np.linalg.lstsq(X, yy, rcond=None); res = yy - X @ b
    sc = T27.E.robust_sd(res); C = np.linalg.inv(X.T @ X); white = sc * np.sqrt(C[1, 1])
    rho = float(np.clip(np.corrcoef(res[:-1], res[1:])[0, 1], -0.5, 0.95)); ar1 = white * np.sqrt((1 + rho) / (1 - rho))
    L = max(2, int(round(len(tt) / max(tt.max() - tt.min(), 1e-6))))   # dates per year
    k = int(np.ceil(len(res) / L)); bs = []
    for _ in range(300):
        st = rng.integers(0, max(1, len(res) - L + 1), k)
        r = np.concatenate([res[s:s + L] for s in st])[:len(res)]
        bs.append(np.linalg.lstsq(X, X @ b + r, rcond=None)[0][1])
    return dict(rate=float(b[1]), scatter_mm=float(sc), n=int(m.sum()), years=float(tt.max() - tt.min()), rho=rho,
                white=float(white), ar1=float(ar1), block=float(np.std(bs, ddof=1)))


def expected_ms(rows, key):
    """Mean square of the site-median-removed miss if each station's miss were pure noise of sigma[key]."""
    sig = np.array([r[key] for r in rows]); grp = np.array([r["site"] + "/" + r["piece"] for r in rows]); out = []
    for _ in range(4000):
        e = rng.normal(0, sig); y = e.copy()
        for g in np.unique(grp): y[grp == g] = e[grp == g] - np.median(e[grp == g])
        out.append(np.mean(y ** 2))
    return float(np.mean(out)), float(np.percentile(out, 5)), float(np.percentile(out, 95))


def main():
    res = {}
    for label, names in (("five_sites_as_PR59", [n for n in T27.SITES if n != "Seattle"]), ("six_sites_with_Seattle", list(T27.SITES))):
        rows = []
        for n in names:
            base = {(r["station"]): r for r in T27.load_site(n, T27.SITES[n]) if r["usable"]}
            st, t, R, G = series(n, T27.SITES[n])
            for i, s in enumerate(st):
                if s not in base: continue
                d = rate_sigmas(t, R[i] - G[i]); rr = rate_sigmas(t, R[i]); gg = rate_sigmas(t, G[i])
                rows.append(dict(site=n, station=s, piece=str(base[s]["piece"]), miss=base[s]["r"], radar_scatter_mm=rr["scatter_mm"],
                                 gnss_scatter_mm=gg["scatter_mm"], **{f"diff_{k}": d[k] for k in ("white", "ar1", "block", "rho", "n", "years")},
                                 **{f"radar_{k}": rr[k] for k in ("white", "ar1", "block")}, **{f"gnss_{k}": gg[k] for k in ("white", "ar1", "block")}))
        ms = float(np.mean([r["miss"] ** 2 for r in rows]))
        out = dict(n=len(rows), rms_miss=ms ** 0.5, mean_radar_scatter_mm=float(np.mean([r["radar_scatter_mm"] for r in rows])),
                   mean_gnss_scatter_mm=float(np.mean([r["gnss_scatter_mm"] for r in rows])), rows=rows, budget={})
        # PR 59's reading (scatter as rate sigma, radar and GNSS added) for reference, then the three rate sigmas of the difference
        for r in rows: r["pr59_sigma"] = float(np.hypot(r["radar_scatter_mm"], r["gnss_scatter_mm"]))
        for key in ("pr59_sigma", "diff_white", "diff_ar1", "diff_block"):
            e, lo, hi = expected_ms(rows, key)
            out["budget"][key] = dict(rms_expected=e ** 0.5, rms_5=lo ** 0.5, rms_95=hi ** 0.5, share=min(1.0, e / ms),
                                      inside_2sd=float(np.mean([abs(r["miss"]) <= 2 * r[key] for r in rows])))
        res[label] = out
        print(label, f"n={out['n']} rms miss {out['rms_miss']:.2f} mm/yr; per-date scatter radar {out['mean_radar_scatter_mm']:.2f} mm, gnss {out['mean_gnss_scatter_mm']:.2f} mm")
        for k, v in out["budget"].items():
            print(f"   {k:11s} expected rms {v['rms_expected']:.2f} (5-95 % {v['rms_5']:.2f}-{v['rms_95']:.2f})  share {v['share']:.2f}  inside 2 sigma {v['inside_2sd']:.2f}")
    OUT.write_text(json.dumps(res, indent=1)); print("wrote", OUT)


if __name__ == "__main__":
    main()

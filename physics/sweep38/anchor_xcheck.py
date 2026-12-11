"""Station-only cross-check of anchor rules (PROTOCOL-38C A15, pushed before any data was pulled).
NOAA ISD hourly 2024 (open data, s3 noaa-global-hourly-pds), local summer, clusters of >= 4 stations within 20 km.
python -m physics.sweep38.anchor_xcheck [fetch|score] -> results/physics/sweep38/anchor_xcheck.json   (cache: /home/user/isd_x)"""
import io, json, pathlib, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
import numpy as np, pandas as pd

CACHE = pathlib.Path("/home/user/isd_x"); OUT = pathlib.Path(__file__).resolve().parents[2] / "results/physics/sweep38/anchor_xcheck.json"
SEEN = {"Bern": (46.95, 7.45), "Ghent": (51.05, 3.72), "Zurich": (47.38, 8.54), "Basel": (47.56, 7.59), "Melbourne": (-37.81, 144.96)}
def km(la1, lo1, la2, lo2): return 111.2 * np.hypot(la1 - la2, (lo1 - lo2) * np.cos(np.radians((la1 + la2) / 2)))
r = lambda v: float(np.sqrt(np.nanmean(np.asarray(v, float) ** 2)))

def clusters():
    h = pd.read_csv(CACHE / "isd-history.csv", dtype=str); h["sid"] = h.USAF + h.WBAN; h = h.astype({"LAT": float, "LON": float, "ELEV(M)": float}).dropna(subset=["LAT", "LON", "ELEV(M)"])
    h = h[(h.END >= "20241201") & (h.BEGIN <= "20240101") & (h.LAT.abs() > 0.01) & (h["ELEV(M)"] > -400)].reset_index(drop=True); la, lo = h.LAT.values, h.LON.values; nb = []
    for i in range(len(h)):
        m = np.abs(la - la[i]) < 0.2; j = np.flatnonzero(m); nb.append(j[km(la[i], lo[i], la[j], lo[j]) <= 20.0])
    used = np.zeros(len(h), bool); per = {}; C = []
    for i in np.argsort([-len(x) for x in nb]):
        j = nb[i][~used[nb[i]]]
        if len(j) < 4 or used[i]: continue
        c = h.CTRY[i]
        if per.get(c, 0) >= 10: continue
        per[c] = per.get(c, 0) + 1; used[j] = True; seen = next((k for k, p in SEEN.items() if km(la[i], lo[i], *p) < 40), None)
        C.append(dict(seed=h["STATION NAME"][i], ctry=c, lat=float(la[i]), lon=float(lo[i]), seen=seen, stations=[dict(sid=h.sid[k], name=h["STATION NAME"][k], lat=float(la[k]), lon=float(lo[k]), elev=float(h["ELEV(M)"][k])) for k in j]))
        if sum(1 for q in C if not q["seen"]) >= 60: break
    return C

def get(sid):
    f = CACHE / f"{sid}.parquet"
    if f.exists(): return
    p = subprocess.run(["curl", "-s", "-m", "180", "--retry", "3", f"https://noaa-global-hourly-pds.s3.amazonaws.com/2024/{sid}.csv"], capture_output=True)
    try:
        d = pd.read_csv(io.BytesIO(p.stdout), usecols=["DATE", "TMP"], dtype=str); t = d.TMP.str.split(",", expand=True); d["T"] = pd.to_numeric(t[0], errors="coerce") / 10.0; d = d[t[1].isin(["1", "5"]) & (d["T"].abs() < 70)]
        d["time"] = pd.to_datetime(d.DATE); d["hour"] = d.time.dt.round("h"); d["off"] = (d.time - d.hour).abs(); d = d[d.off <= pd.Timedelta("30min")].sort_values("off").drop_duplicates("hour"); d[["hour", "T"]].sort_values("hour").to_parquet(f)
    except Exception: pd.DataFrame(dict(hour=pd.to_datetime([]), T=[])).to_parquet(f)

def wmedian(V, w):
    """row-wise weighted median of V (n x k, nan allowed) with weights w (k,)"""
    i = np.argsort(np.where(np.isnan(V), np.inf, V), axis=1); Vs = np.take_along_axis(V, i, 1); W = np.where(np.isnan(Vs), 0.0, w[i]); c = np.cumsum(W, 1); tot = c[:, -1:]
    k = (c >= 0.5 * tot - 1e-12).argmax(1); out = Vs[np.arange(len(V)), k]; out[tot[:, 0] == 0] = np.nan; return out

def score(C):
    rows = []
    for ci, c in enumerate(C):
        south = c["lat"] < 0; S = {}
        for s in c["stations"]:
            d = pd.read_parquet(CACHE / f"{s['sid']}.parquet"); mth = d.hour.dt.month; d = d[mth.isin([1, 2, 12] if south else [6, 7, 8])]
            if len(d) >= 0.6 * (91 if south else 92) * 24: S[s["sid"]] = d.set_index("hour")["T"]
        if len(S) < 4: continue
        st = [s for s in c["stations"] if s["sid"] in S]; T = pd.DataFrame(S)[[s["sid"] for s in st]]; V = T.values; n = len(st); hl = ((T.index.hour + c["lon"] / 15.0) % 24).astype(int); win = np.minimum(hl // 6, 3)
        la = np.array([s["lat"] for s in st]); lo = np.array([s["lon"] for s in st]); el = np.array([s["elev"] for s in st]); E = {k: [] for k in ("R0", "R1", "R2", "R3", "R4")}; EW = {k: {w: [] for w in range(4)} for k in E}
        for t in range(n):
            o = np.array([k for k in range(n) if k != t]); X = V[:, o]; y = V[:, t]; d = km(la[t], lo[t], la[o], lo[o]); P = {}
            P["R0"] = np.nanmedian(X, 1); P["R1"] = np.nanmedian(X - 0.0065 * (el[t] - el[o]), 1)
            # R2: merge stations within 1 km of each other, then distance-weighted median
            g = list(range(len(o)))
            for a in range(len(o)):
                for b in range(a):
                    if km(la[o[a]], lo[o[a]], la[o[b]], lo[o[b]]) < 1.0: g[a] = g[b]; break
            ug = sorted(set(g)); Xm = np.column_stack([np.nanmean(X[:, [k for k in range(len(o)) if g[k] == u]], 1) for u in ug]); dm = np.array([d[[k for k in range(len(o)) if g[k] == u]].mean() for u in ug]); P["R2"] = wmedian(Xm, np.exp(-dm / 5.0))
            # R3: obs-only QC among the others, then median
            keep = np.ones(len(o), bool)
            if len(o) >= 3:
                for a in range(len(o)):
                    dep = X[:, a] - np.nanmedian(np.delete(X, a, 1), 1)
                    if max(abs(np.nanmean(dep[win == w])) for w in range(4)) > 1.5: keep[a] = False
            P["R3"] = np.nanmedian(X[:, keep], 1) if keep.sum() >= 1 else P["R0"]; P["R4"] = X[:, d.argmin()]
            for k in E:
                e = P[k] - y; E[k].append(e)
                for w in range(4): EW[k][w].append(e[win == w])
        row = dict(cluster=c["seed"], ctry=c["ctry"], lat=c["lat"], lon=c["lon"], seen=c["seen"], n=n, elev_range=float(el.max() - el.min()), coast=None)
        for k in E:
            row[k] = r(np.concatenate(E[k]))
            for w, nm in enumerate(("night", "morning", "afternoon", "evening")): row[f"{k}_{nm}"] = r(np.concatenate(EW[k][w]))
        rows.append(row)
    return pd.DataFrame(rows)

if __name__ == "__main__":
    CACHE.mkdir(exist_ok=True)
    if not (CACHE / "isd-history.csv").exists(): subprocess.run(["curl", "-s", "-m", "120", "-o", str(CACHE / "isd-history.csv"), "https://noaa-isd-pds.s3.amazonaws.com/isd-history.csv"], check=True)
    C = clusters(); sids = [s["sid"] for c in C for s in c["stations"]]; print(len(C), "clusters,", len(sids), "stations;", pd.Series([c["ctry"] for c in C]).value_counts().head(12).to_dict(), "seen:", [c["seen"] for c in C if c["seen"]])
    if len(sys.argv) > 1 and sys.argv[1] == "fetch":
        with ThreadPoolExecutor(12) as ex: list(ex.map(get, sids))
        print("fetched"); sys.exit()
    D = score(C); T = D[D.seen.isna()]; rng = np.random.default_rng(38); R = dict(clusters=int(len(T)), stations=int(T.n.sum()), rules={}, seen=D[D.seen.notna()].round(3).to_dict("records"), table=D.round(3).to_dict("records"))
    print(len(D), "clusters scored,", len(T), "in the test; R0 mean RMSE", round(T.R0.mean(), 3))
    for k in ("R1", "R2", "R3", "R4"):
        d = (T.R0 - T[k]).values; bs = [d[rng.integers(0, len(d), len(d))].mean() for _ in range(4000)]; lo, hi = np.quantile(bs, [0.1, 0.9]); ok = bool(d.mean() > 0 and (d > 0).mean() >= 0.65 and lo > 0)
        R["rules"][k] = dict(gain=float(d.mean()), lo=float(lo), hi=float(hi), share_better=float((d > 0).mean()), median_gain=float(np.median(d)), passes=ok, by_window={w: float((T[f"R0_{w}"] - T[f"{k}_{w}"]).mean()) for w in ("night", "morning", "afternoon", "evening")})
        print(f"  {k}: mean gain {d.mean():+.3f} K ({lo:+.3f}..{hi:+.3f}), clusters better {100 * (d > 0).mean():.0f} %, median {np.median(d):+.3f} -> {'PASS' if ok else 'fail'};", {w: round(v, 3) for w, v in R['rules'][k]['by_window'].items()})
    print(D[D.seen.notna()][["cluster", "seen", "n", "R0", "R1", "R2", "R3", "R4"]].round(2).to_string(index=False)); OUT.write_text(json.dumps(R, indent=1, default=float))

"""Protocol 20 part G: are Pawnee's failing station pairs a station-side (GNSS) error or a radar-side spatial error?

python physics/research_ground.py   ->  results/physics/research_ground.json
Descriptive only (Pawnee is spent; nothing is regraded). Written fresh for SPARC / gridzip-lab.
"""
import itertools, json
from datetime import datetime
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
d = np.load(ROOT / "data/insar_m2/fix_rerun/v2_fix_points.npz", allow_pickle=True)
t = np.array([(datetime.strptime(s, "%Y%m%d") - datetime(2000, 1, 1)).days / 365.25 for s in d["dates"]])
R, G, S = d["station_radar_mean_200m_mm"], d["station_gnss_los_mm"], [str(s) for s in d["stations"]]
lat, lon = d["station_lat"], d["station_lon"]


def rate(y, m):
    tt = t[m]; X = np.column_stack([np.ones(m.sum()), tt - tt.mean(), np.sin(2 * np.pi * tt), np.cos(2 * np.pi * tt)])
    return float(np.linalg.lstsq(X, y[m], rcond=None)[0][1])


ok = [i for i in range(len(S)) if np.isfinite(G[i]).sum() >= 10]
gr = {S[i]: rate(G[i], np.isfinite(G[i])) for i in ok}
rr = {S[i]: rate(R[i], np.isfinite(R[i])) for i in ok}
pairs = []
for a, b in itertools.combinations(ok, 2):
    m = np.isfinite(G[a]) & np.isfinite(G[b]) & np.isfinite(R[a]) & np.isfinite(R[b])
    km = float(np.hypot((lat[a] - lat[b]) * 111.2, (lon[a] - lon[b]) * 111.2 * np.cos(np.radians(lat[a]))))
    vg, vr = rate(G[a] - G[b], m), rate(R[a] - R[b], m)
    pairs.append({"pair": f"{S[a]}-{S[b]}", "a": S[a], "b": S[b], "km": km, "n": int(m.sum()), "gnss": vg, "radar": vr, "err": vr - vg})
e = np.array([p["err"] for p in pairs]); names = [S[i] for i in ok]
A = np.zeros((len(pairs), len(names)))
for k, p in enumerate(pairs): A[k, names.index(p["a"])] = 1; A[k, names.index(p["b"])] = -1


def fit(X, y):
    b = np.linalg.lstsq(X, y, rcond=None)[0]; return b, y - X @ b


def loo(X, y):
    out = []
    for k in range(len(y)):
        m = np.arange(len(y)) != k; b = np.linalg.lstsq(X[m], y[m], rcond=None)[0]; out.append(y[k] - X[k] @ b)
    return float(np.sqrt(np.mean(np.square(out))))


lowest2 = sorted(gr, key=lambda s: abs(gr[s] - np.median(list(gr.values()))))[-2:]   # from GNSS rates alone
grp = A @ np.array([1.0 if s in lowest2 else 0.0 for s in names])
X_off = np.vstack([A, np.ones(len(names))]); y_off = np.append(e, 0.0)
models = {"none": np.zeros((len(e), 0)), "station_offset": None, "gnss_group": grp[:, None],
          "distance": None}
out = {"protocol": "physics/PROTOCOL-20.md part G", "gnss_rate": gr, "radar_rate": rr, "gnss_group": lowest2, "pairs": pairs, "models": {}}
tot = float(np.sum(e ** 2))
for k, X in models.items():
    if k == "station_offset":
        b, _ = fit(X_off, y_off); res = e - A @ b; out["station_offsets"] = dict(zip(names, map(float, b)))
        l = None                                            # 4 free offsets on 10 pairs: leave-one-out is not informative
    elif k == "distance":                                   # pair order is arbitrary, so test |e| against distance
        km = np.array([p["km"] for p in pairs]); X1 = np.column_stack([np.ones(len(e)), km]); ae = np.abs(e)
        b, res = fit(X1, ae); out["models"][k] = {"abs_err_slope_per_km": float(b[1]), "explained": 1 - float(np.sum(res ** 2)) / float(np.sum((ae - ae.mean()) ** 2)),
                                               "loo_rms": loo(X1, ae), "rms_left": float(np.sqrt(np.mean(res ** 2)))}
        continue
    elif X.shape[1] == 0: res, l = e, float(np.sqrt(np.mean(e ** 2)))
    else:
        X1 = np.column_stack([X, np.ones(len(e))]) if k == "distance" else X
        b, res = fit(X1, e); l = loo(X1, e)
        if k == "gnss_group": out["gnss_group_offset"] = float(b[0])
    out["models"][k] = {"rms_left": float(np.sqrt(np.mean(res ** 2))), "explained": 1 - float(np.sum(res ** 2)) / tot, "loo_rms": l}
st = max(out["models"]["station_offset"]["explained"], out["models"]["gnss_group"]["explained"])
out["G2"] = "station-side" if st >= 0.7 and out["models"]["distance"]["explained"] < 0.2 else "not station-side"
out["G3"] = {"within_2": int((np.abs(e) <= 2).sum()), "within_5": int((np.abs(e) <= 5).sum()), "n": len(e),
             "p68_abs_err": float(np.percentile(np.abs(e), 68)), "note": "post hoc, OPERA VA1 threshold; not a regrade"}
(ROOT / "results/physics/research_ground.json").write_text(json.dumps(out, indent=1))
print(json.dumps({k: out[k] for k in ("gnss_group", "models", "G2", "G3", "station_offsets")}, indent=1))

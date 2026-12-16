"""Protocol 51H (HeatSim/EXP-2026-010): urban-warmed anchors (H-A) or city-scale heat (H-C)? T0, no model run.
python exp010_anchor_city.py <sites.csv> <exp007_score.json> <station_tpi.csv> <exp008_cities.csv> <out dir>
WorldCover 2021 v200 10 m built (class 50) fraction in a 3 km disk around each A14 anchor and the network centroid."""
import json, math, sys
from pathlib import Path
import numpy as np, pandas as pd, rasterio
from rasterio.windows import from_bounds
from scipy.stats import spearmanr
WC = "/vsicurl/https://esa-worldcover.s3.eu-central-1.amazonaws.com/v200/2021/map/ESA_WorldCover_10m_2021_v200_{t}_Map.tif"
SITES, J, TPI, CIT, OUT = map(Path, sys.argv[1:6]); OUT.mkdir(parents=True, exist_ok=True); R = 3000.0


def tile(la, lo):
    a, o = 3 * math.floor(la / 3), 3 * math.floor(lo / 3)
    return f"{'N' if a >= 0 else 'S'}{abs(a):02d}{'E' if o >= 0 else 'W'}{abs(o):03d}"


def built(la, lo):
    k = 111320.0 * math.cos(math.radians(la)); dla, dlo = R / 111320.0, R / k; num = den = 0
    for t in {tile(la + sa * dla, lo + so * dlo) for sa in (-1, 1) for so in (-1, 1)}:      # disk may cross a 3-degree tile edge
        with rasterio.open(WC.format(t=t)) as src:
            w = from_bounds(lo - dlo, la - dla, lo + dlo, la + dla, src.transform).round_offsets().round_lengths()
            a = src.read(1, window=w, boundless=True, fill_value=0); tr = src.window_transform(w)
        jj, ii = np.meshgrid(np.arange(a.shape[1]), np.arange(a.shape[0])); x, y = tr * (jj + 0.5, ii + 0.5)
        m = (np.hypot((y - la) * 111320.0, (x - lo) * k) <= R) & (a > 0); num += int((a[m] == 50).sum()); den += int(m.sum())
    return num / den


S = pd.read_csv(SITES, dtype={"site": str}).dropna(subset=["lat", "lon"]); res = json.loads(J.read_text())
tpi = pd.read_csv(TPI, dtype={"sid": str}).drop_duplicates("sid").set_index("sid"); C = pd.read_csv(CIT)[["city", "obs", "model", "resid"]]
rows = []
for city in C.city:
    g = S[S.city == city]; cla, clo = g.lat.mean(), g.lon.mean(); anc = [s for s, a in res[city]["stations"].items() if a.get("a14")]
    ab = [built(tpi.loc[s, "lat"], tpi.loc[s, "lon"]) for s in anc]
    dist = [math.hypot((tpi.loc[s, "lat"] - cla) * 111.32, (tpi.loc[s, "lon"] - clo) * 111.32 * math.cos(math.radians(cla))) for s in anc]
    rows.append(dict(city=city, anchor_b3k=float(np.mean(ab)), net_b3k=built(cla, clo), anchor_dist_km=float(np.mean(dist)),
                     anchors=";".join(f"{tpi.loc[s, 'name']}:{b:.2f}" for s, b in zip(anc, ab)))); print(rows[-1], flush=True)
D = C.merge(pd.DataFrame(rows), on="city"); D.round(4).to_csv(OUT / "exp010_cities.csv", index=False)
rng = np.random.default_rng(51)


def perm(x, y, n=20000):
    r0 = spearmanr(x, y)[0]; rr = np.array([spearmanr(x, rng.permutation(y))[0] for _ in range(n)])
    return float(r0), float((rr <= r0).mean()), float((rr >= r0).mean())


out = {}
for tag, T in (("all11", D), ("no_amsterdam", D[D.city != "Amsterdam"])):
    ra, pa, _ = perm(T.anchor_b3k.values, T.resid.values); rc, _, pc = perm(T.net_b3k.values, T.resid.values)
    HA, HC = (ra <= -0.6 and abs(rc) < 0.6), (rc >= 0.6 and ra > -0.6)
    out[tag] = dict(n=len(T), rho_resid_anchor_b3k=ra, p_anchor_neg=pa, rho_resid_net_b3k=rc, p_net_pos=pc,
                    rho_anchor_net=float(spearmanr(T.anchor_b3k, T.net_b3k)[0]), rho_resid_dist=float(spearmanr(T.anchor_dist_km, T.resid)[0]),
                    rho_obs_anchor_b3k=float(spearmanr(T.anchor_b3k, T.obs)[0]), rho_model_anchor_b3k=float(spearmanr(T.anchor_b3k, T.model)[0]),
                    verdict="H-A" if HA else ("H-C" if HC else "undecided"))
(OUT / "exp010_result.json").write_text(json.dumps(out, indent=1)); print(D.drop(columns="anchors").round(3).to_string()); print(json.dumps(out, indent=1))

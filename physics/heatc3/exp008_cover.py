"""Protocol 49H (HeatSim/EXP-2026-008): sensor settings vs the city spread in observed night contrast (T0, no model run).
python exp008_cover.py <sites.csv> <exp007_score.json> <station_tpi.csv> <out dir>
sites.csv: city,site,lat,lon (FAIRUrbTemp headers). exp007_score.json: per city, stations{sid: {a14}} and
night_contrast_obs / night_contrast_model (EXP-007 output, already fixed). WorldCover 2021 v200 10 m read from its public
AWS bucket (CC BY 4.0). Built = class 50, tree = class 10; fraction of 10 m pixels whose centre is within R m."""
import json, math, sys
from pathlib import Path
import numpy as np, pandas as pd, rasterio
from rasterio.windows import from_bounds
from scipy.stats import spearmanr
R = 50.0
WC = "/vsicurl/https://esa-worldcover.s3.eu-central-1.amazonaws.com/v200/2021/map/ESA_WorldCover_10m_2021_v200_{t}_Map.tif"
SITES, J, TPI, OUT = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3]), Path(sys.argv[4]); OUT.mkdir(parents=True, exist_ok=True)
_open = {}


def tile(la, lo):
    a, o = 3 * math.floor(la / 3), 3 * math.floor(lo / 3)
    return f"{'N' if a >= 0 else 'S'}{abs(a):02d}{'E' if o >= 0 else 'W'}{abs(o):03d}"


def cover(la, lo):
    t = tile(la, lo)
    if t not in _open: _open[t] = rasterio.open(WC.format(t=t))
    src = _open[t]; dla = R / 111320.0; dlo = R / (111320.0 * math.cos(math.radians(la)))
    w = from_bounds(lo - dlo - 1e-4, la - dla - 1e-4, lo + dlo + 1e-4, la + dla + 1e-4, src.transform).round_offsets().round_lengths()
    a = src.read(1, window=w, boundless=True, fill_value=0); tr = src.window_transform(w)
    jj, ii = np.meshgrid(np.arange(a.shape[1]), np.arange(a.shape[0])); x, y = tr * (jj + 0.5, ii + 0.5)
    d = np.hypot((y - la) * 111320.0, (x - lo) * 111320.0 * math.cos(math.radians(la))); v = a[(d <= R) & (a > 0)]
    if v.size == 0: return np.nan, np.nan
    return float((v == 50).mean()), float((v == 10).mean())


S = pd.read_csv(SITES, dtype={"site": str}); S["city"] = S.city.replace({"Novi Sad": "NoviSad", "Novi_Sad": "NoviSad"})
res = json.loads(J.read_text()); tpi = pd.read_csv(TPI, dtype={"sid": str}).drop_duplicates("sid").set_index("sid")
rows, pts = [], []
for city, v in res.items():
    if "skipped" in v: continue
    g = S[S.city == city].dropna(subset=["lat", "lon"])
    anc = [s for s, a in v["stations"].items() if a.get("a14")]
    sv = [cover(r.lat, r.lon) for r in g.itertuples()]; av = [cover(tpi.loc[s, "lat"], tpi.loc[s, "lon"]) for s in anc]
    for r, (b, t) in zip(g.itertuples(), sv): pts.append(dict(city=city, kind="sensor", id=r.site, lat=r.lat, lon=r.lon, built50=b, tree50=t))
    for s, (b, t) in zip(anc, av): pts.append(dict(city=city, kind="anchor", id=s, lat=tpi.loc[s, "lat"], lon=tpi.loc[s, "lon"], built50=b, tree50=t))
    sb, st = np.nanmean([x[0] for x in sv]), np.nanmean([x[1] for x in sv]); ab, at = np.mean([x[0] for x in av]), np.mean([x[1] for x in av])
    rows.append(dict(city=city, n_sensors=len(g), n_anchors=len(anc), sensor_built50=sb, anchor_built50=ab, dB=sb - ab,
                     sensor_tree50=st, anchor_tree50=at, dT=st - at, obs=v["night_contrast_obs"], model=v["night_contrast_model"]))
    print(rows[-1], flush=True)
C = pd.DataFrame(rows); C["resid"] = C.obs - C.model; pd.DataFrame(pts).to_csv(OUT / "exp008_points.csv", index=False)
C.round(4).to_csv(OUT / "exp008_cities.csv", index=False)
rng = np.random.default_rng(49); N = 20000


def perm_p(x, y):
    r0 = spearmanr(x, y)[0]; rr = np.array([spearmanr(x, rng.permutation(y))[0] for _ in range(N)]); return float(r0), float((rr >= r0).mean())


def power(x, y, target=0.6, n=2000):
    """Planted: y* = beta*x + noise, noise sd = sd of y's residual after a line on x; beta tuned so the mean rho is ~target."""
    xs = (x - x.mean()) / x.std(); sd = np.std(y); out = {}
    for beta in np.linspace(0.05, 3, 60) * sd:
        r = [spearmanr(xs, beta * xs + rng.normal(0, sd, len(x)))[0] for _ in range(300)]
        if np.mean(r) >= target: break
    r = np.array([spearmanr(xs, beta * xs + rng.normal(0, sd, len(x)))[0] for _ in range(n)])
    return dict(beta_over_sd=float(beta / sd), mean_rho=float(r.mean()), hit_rate=float((r >= 0.6).mean()))


out = {}
for tag, D in (("all11", C), ("no_amsterdam", C[C.city != "Amsterdam"])):
    rho, p = perm_p(D.dB.values, D.obs.values)
    bot3 = list(D.nsmallest(3, "sensor_built50").city)
    out[tag] = dict(n=len(D), rho_dB_obs=rho, p_perm=p, bottom3_sensor_built50=bot3,
                    P1=rho >= 0.6, P2=("Berlin" in bot3 and "Birmingham" in bot3),
                    rho_dT_obs=float(spearmanr(D.dT, D.obs)[0]), rho_dB_model=float(spearmanr(D.dB, D.model)[0]),
                    rho_dB_resid=float(spearmanr(D.dB, D.resid)[0]), rho_sensorB_obs=float(spearmanr(D.sensor_built50, D.obs)[0]))
    out[tag]["verdict"] = "PASS" if out[tag]["P1"] and out[tag]["P2"] else ("FAIL" if rho < 0.3 else "UNDECIDED")
out["planted"] = power(C.dB.values, C.obs.values)
(OUT / "exp008_result.json").write_text(json.dumps(out, indent=1))
print(C.round(3).to_string()); print(json.dumps(out, indent=1))

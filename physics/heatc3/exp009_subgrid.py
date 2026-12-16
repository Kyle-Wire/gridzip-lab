"""Protocol 50H (HeatSim/EXP-2026-009): sub-grid setting (R) or flat night physics (P)? T0, no model run.
python exp009_subgrid.py <sites.csv> <exp008_cities.csv> <c3f sensorhour parquet> <out dir>
Per sensor: WorldCover 2021 10 m built50 (disk r 50 m, as 49H), built300 and tree300 (300 m square centred on the
sensor, stand-in for the HeatSim cell), tree50. Between cities (11 rows) and within city (residual gate, group = city)."""
import json, math, sys
from pathlib import Path
import numpy as np, pandas as pd, rasterio
from rasterio.windows import from_bounds
from scipy.stats import spearmanr
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from physlib import residuals as RS
WC = "/vsicurl/https://esa-worldcover.s3.eu-central-1.amazonaws.com/v200/2021/map/ESA_WorldCover_10m_2021_v200_{t}_Map.tif"
SITES, CIT, SH, OUT = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3]), Path(sys.argv[4]); OUT.mkdir(parents=True, exist_ok=True)
_open = {}


def tile(la, lo):
    a, o = 3 * math.floor(la / 3), 3 * math.floor(lo / 3)
    return f"{'N' if a >= 0 else 'S'}{abs(a):02d}{'E' if o >= 0 else 'W'}{abs(o):03d}"


def cover(la, lo):
    t = tile(la, lo)
    if t not in _open: _open[t] = rasterio.open(WC.format(t=t))
    src = _open[t]; k = 111320.0 * math.cos(math.radians(la)); h = 150.0
    w = from_bounds(lo - h / k - 1e-4, la - h / 111320.0 - 1e-4, lo + h / k + 1e-4, la + h / 111320.0 + 1e-4, src.transform).round_offsets().round_lengths()
    a = src.read(1, window=w, boundless=True, fill_value=0); tr = src.window_transform(w)
    jj, ii = np.meshgrid(np.arange(a.shape[1]), np.arange(a.shape[0])); x, y = tr * (jj + 0.5, ii + 0.5)
    dy, dx = (y - la) * 111320.0, (x - lo) * k; ok = a > 0
    disk = ok & (np.hypot(dx, dy) <= 50.0); box = ok & (np.abs(dx) <= h) & (np.abs(dy) <= h)
    f = lambda m, c: float((a[m] == c).mean()) if m.any() else np.nan
    return f(disk, 50), f(box, 50), f(disk, 10), f(box, 10)


S = pd.read_csv(SITES, dtype={"site": str}).dropna(subset=["lat", "lon"]); C = pd.read_csv(CIT)
S = S[S.city.isin(C.city)].copy()
v = np.array([cover(r.lat, r.lon) for r in S.itertuples()]); S[["built50", "built300", "tree50", "tree300"]] = v
S["sub"] = S.built50 - S.built300; S.to_csv(OUT / "exp009_sensors.csv", index=False)
g = S.groupby("city")[["built50", "built300", "sub", "tree50", "tree300"]].mean().reset_index(); C = C.merge(g, on="city", suffixes=("_49h", ""))
C.round(4).to_csv(OUT / "exp009_cities.csv", index=False)
rng = np.random.default_rng(50)


def perm(x, y, n=20000):
    r0 = spearmanr(x, y)[0]; rr = np.array([spearmanr(x, rng.permutation(y))[0] for _ in range(n)]); return float(r0), float((rr >= r0).mean()), float((rr <= r0).mean())


out = {}
for tag, D in (("all11", C), ("no_amsterdam", C[C.city != "Amsterdam"])):
    r_sub, p_sub, _ = perm(D["sub"].values, D.resid.values); r_b3, p_b3, _ = perm(D.built300.values, D.resid.values)
    R1 = int((D["sub"] > 0).sum()); verdict = "R" if r_sub >= 0.6 else ("P" if (r_sub < 0.3 and r_b3 >= 0.6) else "undecided")
    out[tag] = dict(n=len(D), R1_sub_pos=R1, R1_pass=R1 >= (8 if tag == "all11" else 7), rho_resid_sub=r_sub, p_sub=p_sub,
                    rho_resid_built300=r_b3, p_built300=p_b3, rho_obs_built300=float(spearmanr(D.built300, D.obs)[0]),
                    rho_model_built300=float(spearmanr(D.built300, D.model)[0]), verdict=verdict,
                    slope_obs_per10_b300=float(np.polyfit(D.built300 * 100, D.obs, 1)[0] * 10), slope_model_per10_b300=float(np.polyfit(D.built300 * 100, D.model, 1)[0] * 10))
# within city: per-sensor mean night residual (model - obs), 7 c3f DEV cities
H = pd.read_parquet(SH); H = H[H.win == "night"]; H["site"] = H.site.astype(str)
P = H.groupby(["city", "site"]).e.agg(["mean", "size"]).reset_index().rename(columns={"mean": "e_night", "size": "n_hours"})
P = P[P.n_hours >= 100].merge(S[["city", "site", "built50", "built300", "sub", "tree50"]], on=["city", "site"], how="inner").dropna()
P["e_dm"] = P.e_night - P.groupby("city").e_night.transform("mean")
meta = dict(engine="HeatSim", commit="c3f (0.7.0 4e8cd38 + switches)", run="p43_c3f_sensorhour, night 0-5 h local, per-sensor mean", bucket="DEV",
            y="e_night", y_def="model minus observed, K, per-sensor mean over night hours", unit="K", groups="city",
            inputs={"sub": dict(unit="fraction", meaning="WorldCover built within 50 m minus within centred 300 m box", uses_obs=False, cap=None),
                    "built300": dict(unit="fraction", meaning="WorldCover built in centred 300 m box (cell stand-in)", uses_obs=False, cap=None),
                    "tree50": dict(unit="fraction", meaning="WorldCover tree within 50 m", uses_obs=False, cap=None)})
RS.write(P, meta, OUT / "exp009_within.csv"); t = RS.load(OUT / "exp009_within.csv")
gate = RS.gate(t)
wc = {c: dict(n=len(d), rho_sub=float(spearmanr(d["sub"], d.e_night)[0])) for c, d in P.groupby("city") if len(d) >= 6}
out["within"] = dict(n_sensors=len(P), per_city=wc, pooled_rho_demeaned_sub=float(spearmanr(P["sub"], P.e_dm)[0]),
                     slope_K_per_10pts_sub=float(np.polyfit(P["sub"] * 100, P.e_dm, 1)[0] * 10), gate=gate)
(OUT / "exp009_result.json").write_text(json.dumps(out, indent=1, default=float))
print(C[["city", "built50", "built300", "sub", "obs", "model", "resid"]].round(3).to_string()); print(json.dumps(out, indent=1, default=float))

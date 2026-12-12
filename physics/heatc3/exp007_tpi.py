"""HeatSim/EXP-2026-007 (Protocol 48H): station siting index from outside data only (no temperatures read).
TPI = ISD reported station elevation - mean Copernicus GLO-30 surface height within R m of the listed position.
python exp007_tpi.py <isd-history.csv> <out.csv>   (DEM read as cloud-optimised GeoTIFF from the AWS open-data bucket)"""
import math, sys
import numpy as np, pandas as pd, rasterio
from rasterio.windows import from_bounds
R = 2000.0; CITIES = {  # rough centres; every ISD station within 45 km is listed (domains are <= 60 km wide)
    "Berlin": (52.52, 13.40), "Birmingham": (52.48, -1.90), "NoviSad": (45.26, 19.83), "Turku": (60.45, 22.27),
    "Freiburg": (47.99, 7.85), "Basel": (47.56, 7.59), "Bern": (46.95, 7.45), "Biel": (47.14, 7.25), "Zurich": (47.37, 8.54),
    "Amsterdam": (52.37, 4.90), "Ghent": (51.05, 3.72), "Rennes": (48.11, -1.68)}
def tile(la, lo):
    a, o = math.floor(la), math.floor(lo)
    n = f"Copernicus_DSM_COG_10_{'N' if a >= 0 else 'S'}{abs(a):02d}_00_{'E' if o >= 0 else 'W'}{abs(o):03d}_00_DEM"
    return f"https://copernicus-dem-30m.s3.amazonaws.com/{n}/{n}.tif"
def ring(la, lo):
    dla = R / 111320.0; dlo = R / (111320.0 * math.cos(math.radians(la))); vals = []
    for a in {math.floor(la - dla), math.floor(la + dla)}:
        for o in {math.floor(lo - dlo), math.floor(lo + dlo)}:
            with rasterio.open(tile(a + 0.5, o + 0.5)) as src:
                w = from_bounds(lo - dlo, la - dla, lo + dlo, la + dla, src.transform).round_offsets().round_lengths()
                z = src.read(1, window=w, boundless=True, fill_value=np.nan).astype(float); t = src.window_transform(w)
                jj, ii = np.meshgrid(np.arange(z.shape[1]), np.arange(z.shape[0]))
                x, y = t * (jj + 0.5, ii + 0.5)
                d = np.hypot((y - la) * 111320.0, (x - lo) * 111320.0 * math.cos(math.radians(la)))
                vals.append(z[(d <= R) & np.isfinite(z) & (z > -100)])
    v = np.concatenate(vals); return float(v.mean()), float(v.std())
h = pd.read_csv(sys.argv[1], dtype=str); h["sid"] = h.USAF + h.WBAN
for c in ("LAT", "LON", "ELEV(M)"): h[c] = pd.to_numeric(h[c], errors="coerce")
h = h[(h.END >= "20150101") & h.LAT.notna() & (h["ELEV(M)"] > -100)]; rows = []
for city, (la0, lo0) in CITIES.items():
    d = np.hypot((h.LAT - la0) * 111.32, (h.LON - lo0) * 111.32 * math.cos(math.radians(la0)))
    for _, s in h[d <= 45].iterrows():
        m, sd = ring(s.LAT, s.LON)
        rows.append(dict(city=city, sid=s.sid, name=s["STATION NAME"], lat=s.LAT, lon=s.LON, elev=s["ELEV(M)"],
                         ring_mean=round(m, 1), ring_sd=round(sd, 1), tpi=round(s["ELEV(M)"] - m, 1)))
        print(rows[-1], flush=True)
pd.DataFrame(rows).to_csv(sys.argv[2], index=False)

"""River: downstream-control terms with the bed deficit held in (11 Dec 2026). Rows from the river thread (FloodSim luostt 4110d39,
benchmarks/cycles/c2/downstream/downstream.csv), 10 fast-loop DEV rivers. Residual of G3 error on deficit, then each term against it
(permutation of the residual, family = max |rho| over terms). At n = 10 a term needs about |rho| 0.77."""
import io, json, pathlib
import numpy as np, pandas as pd
from scipy import stats
OUT = pathlib.Path(__file__).resolve().parents[2] / "results/physics/sweep38/river_downstream.json"
CSV = """site,g3_err,deficit,grade,hump_m,sill_dist,min_width,width_ratio,crossings_1km,outlet_dist,slope_break,wse_excess_300m
CO,-0.290,-1.234,meas-all,0.84,5,4,0.40,0,1145,0.91,0.57
SD,-0.336,-0.884,est,1.23,5,3,,,1981,,0.46
AL,-0.123,0.838,est,0.05,131,18,0.60,1,2326,7.87,2.43
MN,0.477,1.184,meas-all,0.03,14,21,0.88,0,1902,2.47,1.61
WV,0.605,0.694,meas-all,0.26,5,27,0.46,0,1945,0.18,2.70
PA,-0.042,0.204,meas-all,0.06,11,31,1.03,1,2623,2.27,1.96
NY,1.121,2.659,meas-low,-0.99,5,13,0.59,1,1811,0.76,1.43
NH,0.738,1.091,meas-all,0.08,47,17,1.21,0,1956,-5.18,2.12
TN,0.538,0.815,est,-0.01,5,63,1.62,1,581,17.17,3.95
CA,-0.464,0.349,est,0.13,13,11,0.85,0,1621,1.24,0.71"""
d = pd.read_csv(io.StringIO(CSV)); b = np.polyfit(d.deficit, d.g3_err, 1); d["res"] = d.g3_err - np.polyval(b, d.deficit); rng = np.random.default_rng(38)
terms = ["hump_m", "sill_dist", "min_width", "width_ratio", "crossings_1km", "outlet_dist", "slope_break", "wse_excess_300m"]
rho = {t: float(stats.spearmanr(d.res[d[t].notna()], d[t].dropna()).statistic) for t in terms}
null = [max(abs(stats.spearmanr(p[d[t].notna().values], d[t].dropna()).statistic) for t in terms) for p in (rng.permutation(d.res.values) for _ in range(4999))]
R = dict(n=len(d), slope_err_per_m_deficit=float(b[0]), intercept=float(b[1]), rho_err_deficit=float(stats.spearmanr(d.g3_err, d.deficit).statistic), res_sd=float(d.res.std()), err_sd=float(d.g3_err.std()),
         residual={r.site: round(float(r.res), 3) for r in d.itertuples()}, terms={t: dict(rho=rho[t], fam_p=float(np.mean(np.array(null) >= abs(rho[t])))) for t in terms})
print(json.dumps(R, indent=1)); OUT.write_text(json.dumps(R, indent=1))

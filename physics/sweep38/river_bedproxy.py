"""River: can gauge-free inputs predict the surveyed bed deficit (lidar low minus surveyed bed) at the 23 DEV gauges? (11 Dec 2026)
Table from the river thread: FloodSim claude/project-thread-7aa8x5 benchmarks/cycles/c2/bedproxy/rows.csv. Declared before reading it:
the hydraulic-geometry depth at the flight-day flow, d = (n Q / (W S^0.5))^0.6, is the best single term and its leave-one-out error is at
least 20 % under the plain mean's. PYTHONPATH=.:physics python physics/sweep38/river_bedproxy.py"""
import io, json, pathlib, subprocess, sys
import numpy as np, pandas as pd
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
from physlib import scan as S
from sweep37 import tables as T
OUT = pathlib.Path(__file__).resolve().parents[2] / "results/physics/sweep38/river_bedproxy.json"
d = pd.read_csv(io.StringIO(subprocess.run(["git", "-C", "/home/user/FloodSim", "show", "origin/claude/project-thread-7aa8x5:benchmarks/cycles/c2/bedproxy/rows.csv"], capture_output=True, text=True, check=True).stdout))
c = pd.DataFrame([{k: v for k, v in s.items() if k != "meas"} for s in json.loads(T._git("origin/pr-luostt", "benchmarks/cycles/c2/triage/c2-sites.json"))]); c["site"] = c.id.astype(int)
d = d.merge(c[["site", "W3bf", "W3_10", "D3_10", "D3bf", "alt"]], on="site", how="left"); y = d.surveyed_deficit_m.values
W = np.where(d.lidar_flat_width_m > 0, d.lidar_flat_width_m, d.W3_10); S0 = np.maximum(d.reach_slope.values, 2e-4)
d["hg_depth"] = (0.04 * d.q_flight_nwm / (W * np.sqrt(S0))) ** 0.6; d["hg_depth_mean"] = (0.04 * d.nwm_mean_m3s / (W * np.sqrt(S0))) ** 0.6
d["pool"] = np.log(np.maximum(d.lidar_ws_slope, 1e-5) / S0); d["log_area"] = np.log(d.drainage_km2); d["forest"] = d.bank_landcover.isin([41, 42, 43, 90]).astype(float); d["est"] = d.survey_how.str.startswith("est").astype(float)
terms = ["hg_depth", "hg_depth_mean", "q_flight_over_q2", "q_flight_over_nwm_mean", "lidar_ws_slope", "reach_slope", "pool", "lidar_flat_width_m", "log_area", "bridge_within_200m", "lidar_year", "forest", "D3_10", "D3bf", "alt", "est"]


def loo(x, yy):
    e = []
    for i in range(len(yy)):
        m = np.arange(len(yy)) != i; b = np.polyfit(x[m], yy[m], 1) if x is not None else None; e.append(yy[i] - (np.polyval(b, x[i]) if b is not None else yy[m].mean()))
    return float(np.sqrt(np.mean(np.square(e))))


R = {}
for name, ok in (("all 23", np.ones(len(d), bool)), ("17 with a flight-day flow", d.q_flight_nwm.notna().values & (d.q_flight_nwm > 0).values), ("15 with a measured max depth", (d.est == 0).values)):
    use = [t for t in terms if np.isfinite(d[t][ok]).all() and d[t][ok].std() > 0]; sc = S.screen(y[ok], {t: d[t][ok].values.astype(float) for t in use}, None, n_perm=1999, seed=38)["signals"]
    base = loo(None, y[ok]); R[name] = dict(n=int(ok.sum()), sd=float(y[ok].std()), loo_mean=base, terms={t: dict(rho=sc[t]["rho"], fam_p=sc[t]["fam_p"], loo=loo(d[t][ok].values.astype(float), y[ok])) for t in use})
    print(f"\n{name}: n {ok.sum()}  leave-one-out error of the plain mean {base:.3f} m")
    for t, v in sorted(R[name]["terms"].items(), key=lambda kv: kv[1]["loo"]): print(f"  {t:24s} rho {v['rho']:+.2f} fam_p {v['fam_p']:.3f}  loo {v['loo']:.3f} ({100 * (v['loo'] / base - 1):+.0f} %)")
k = d.q_flight_nwm.notna() & (d.q_flight_nwm > 0); R["hg_as_is"] = dict(rmse=float(np.sqrt(np.mean((d.hg_depth[k] - y[k]) ** 2))), bias=float((d.hg_depth[k] - y[k]).mean()), zero=float(np.sqrt(np.mean(y[k] ** 2))))
print("\nhydraulic-geometry depth used as the deficit, as is:", R["hg_as_is"]); OUT.write_text(json.dumps(R, indent=1))

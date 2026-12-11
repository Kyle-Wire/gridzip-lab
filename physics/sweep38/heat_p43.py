"""Loop help for the heat thread (its Protocol 43, cold nights after the half-pair fix): night city-hours of
/mnt/project-files/heat-error-research/tables/p43_k050_cityhour.parquet through the group-aware screen (rotation
null in time within city), bent read and left-city-out gain forecasts. DEV cities only.
python -m physics.sweep38.heat_p43 -> results/physics/sweep38/heat_p43.json.  e = model minus measured street air temperature, K."""
import json, pathlib
import numpy as np, pandas as pd
from physlib import causal as C, scan as S

OUT = pathlib.Path(__file__).resolve().parents[2] / "results/physics/sweep38/heat_p43.json"; BAR = 0.05

if __name__ == "__main__":
    d = pd.read_parquet("/mnt/project-files/heat-error-research/tables/p43_k050_cityhour.parquet"); d = d[d.win == "night"].dropna(subset=["e"]).sort_values(["city", "time"]).reset_index(drop=True)
    d["clear_calm"] = (1 - d.cloud) / (1 + d.U); d["stable_shallow"] = (1 - d.cloud) / (1 + d.U) * (d.hbl < 150)
    y = d.e.values; g = d.city.values; order = d.time.astype("int64").values; names = ["hbl", "cloud", "U", "rain", "Sprev", "level", "uhi_model", "hl", "clear_calm", "stable_shallow"]
    X = {k: d[k].fillna(d[k].median()).values.astype(float) for k in names}; rmse = lambda v: float(np.sqrt(np.mean(v ** 2)))
    sc = S.screen(y, X, g, n_perm=499, seed=38, order=order, shift=True)["signals"]; sh = C.shape_screen(y, X, g, n_perm=499, seed=38, order=order, shift=True)["inputs"]; gr = C.graph(y, X, g, order=order, shift=True, seed=38)
    R = dict(n=len(y), cities=int(d.city.nunique()), mean=float(y.mean()), typical=C._typ(y), rmse=rmse(y), rmse_minus_mean=rmse(y - y.mean()), direct=gr["direct"], inputs={})
    print(f"night city-hours {len(y)}, mean {y.mean():+.2f} K, median |e| {R['typical']:.2f}, RMSE {R['rmse']:.2f} (after removing the mean {R['rmse_minus_mean']:.2f}); direct {gr['direct']}")
    c, G = S._codes(g, len(y))
    for k in names:
        a, b = C.gain_forecast(y, X[k], g, bar=BAR, n_boot=300, seed=38), C.gain_forecast(y, X[k], g, bar=BAR, n_boot=300, seed=38, bins=5)
        # RMSE gain of a bent fix, left-city-out, and how many cities it helps
        new = y.copy()
        for q in range(G):
            te = c == q; ed = C._edges(X[k][~te], 5); bt = np.searchsorted(ed, X[k][~te], side="right"); mu = np.bincount(bt, weights=y[~te] - y[~te].mean(), minlength=len(ed) + 1) / np.maximum(np.bincount(bt, minlength=len(ed) + 1), 1)
            new[te] = y[te] - mu[np.searchsorted(ed, X[k][te], side="right")]
        better = int(sum(rmse(new[c == q]) < rmse(y[c == q]) for q in range(G)))
        R["inputs"][k] = dict(rho=sc[k]["rho"], level=sc[k]["level"], fam_p=sc[k]["fam_p"], bent_fam_p=sh[k]["fam_p"], bent_level=sh[k]["level"], curve=sh[k]["curve"], direct=gr["inputs"].get(k, {}).get("direct"),
                              line=dict(gain=a["gain"], lo=a["lo"], hi=a["hi"]), bins=dict(gain=b["gain"], lo=b["lo"], hi=b["hi"]), rmse_gain_bins=rmse(y) - rmse(new), cities_better=better)
        v = R["inputs"][k]; print(f"  {k:15s} rho {v['rho']:+.2f} ({v['level'][:3]}) p {v['fam_p']:.3f} bent {v['bent_fam_p']:.3f} direct {v['direct']} | median gain line {a['gain']:+.3f} ({a['lo']:+.3f}) bins {b['gain']:+.3f} ({b['lo']:+.3f}..{b['hi']:+.3f}) | RMSE gain {v['rmse_gain_bins']:+.3f} K, {better}/7 cities | {[(round(q['x'], 2), round(q['y'], 2)) for q in v['curve']]}")
    # the proposed knob: where is the cold bias? mean error by stable-shallow class, per city
    cls = (d.hbl < 150) & (d.cloud < 0.3) & (d.U < 2.5); R["stable_shallow_class"] = dict(share=float(cls.mean()), mean_in=float(y[cls].mean()), mean_out=float(y[~cls].mean()), per_city={q: [float(d.e[(d.city == q) & cls].mean()), float(d.e[(d.city == q) & ~cls].mean()), int(((d.city == q) & cls).sum())] for q in d.city.unique()})
    print("stable+shallow+clear nights:", json.dumps(R["stable_shallow_class"], default=float)[:600])
    OUT.write_text(json.dumps(R, indent=1, default=float))

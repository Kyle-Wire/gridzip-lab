"""Loop cycle 1 help for the hurricane thread: its DEV intensity residual tables (I1, I2) through the
group-aware screen, Bayesian inclusion, cause graph, curved-effect read (A6) and gain forecasts.

python -m physics.sweep38.hurricane_intensity  -> results/physics/sweep38/hurricane_intensity.json
Tables: /mnt/project-files/hurricane/cycle2/tables/I{1,2}.csv.gz (DEV seasons only; y = real minus forecast peak wind, kt).
obs_change is part of the target and is never an input; track_err and nhc_minus_model are markers (tagged).
Rows in a storm are consecutive starts, so within-storm checks rotate in time order. Bar (hurricane triage):
gain >= 0.5 kt of the typical miss with the 10th percentile above 0."""
import json, pathlib
import numpy as np, pandas as pd
from physlib import causal as C, scan as S

SRC = pathlib.Path("/mnt/project-files/hurricane/cycle2/tables"); OUT = pathlib.Path(__file__).resolve().parents[2] / "results/physics/sweep38/hurricane_intensity.json"
MARK = {"track_err": "uses the observed track", "nhc_minus_model": "another forecaster's answer: a marker"}
BAR = 0.5


def run(d, label, drop=()):
    d = d.sort_values(["group", "t0"]).reset_index(drop=True); y = d.y.values.astype(float); g = d.group.values; order = d.t0.rank(method="dense").values
    X = {k: d[k].values.astype(float) for k in d.columns if k not in ("y", "group", "t0", "obs_change", *drop) and d[k].std() > 0}
    sc = S.screen(y, X, g, n_perm=499, seed=38, order=order, shift=True)["signals"]; sh = C.shape_screen(y, X, g, n_perm=499, seed=38, order=order, shift=True)
    bm = C.bma(y, X, g, order=order); gr = C.graph(y, X, g, order=order, shift=True, seed=38)
    out = dict(label=label, n=len(y), storms=int(d.group.nunique()), typical=C._typ(y), mean=float(y.mean()), inputs={})
    for k in X:
        a, b = C.gain_forecast(y, X[k], g, bar=BAR, n_boot=300, seed=38), C.gain_forecast(y, X[k], g, bar=BAR, n_boot=300, seed=38, bins=5); s = sh["inputs"].get(k, {})
        out["inputs"][k] = dict(rho=sc[k]["rho"], q=sc[k]["q"], fam_p=sc[k]["fam_p"], bent_fam_p=s.get("fam_p"), bent_level=s.get("level"), curve=s.get("curve"),
                                pip=bm.get("pip", {}).get(k), direct=gr["inputs"].get(k, {}).get("direct"), marker=MARK.get(k),
                                line=dict(gain=a["gain"], lo=a["lo"], hi=a["hi"]), bins=dict(gain=b["gain"], lo=b["lo"], hi=b["hi"]),
                                worth=bool(max((a["gain"], a["lo"]), (b["gain"], b["lo"]))[0] >= BAR and (b["lo"] > 0 if b["gain"] >= a["gain"] else a["lo"] > 0)))
    return out


if __name__ == "__main__":
    R = {}
    for nm in ("I1", "I2"):
        d = pd.read_csv(SRC / f"{nm}.csv.gz")
        R[f"{nm}_all"] = run(d, f"{nm} all leads")
        for L in (24, 48, 72): R[f"{nm}_{L}h"] = run(d[d.lead_h == L], f"{nm} {L} h", drop=("lead_h",))
        f = d[d.lead_h == 72].copy(); f["y"] = (f.obs_change >= 45).astype(float)          # which starts become fast strengtheners (the RI index question)
        R[f"{nm}_fast72"] = run(f, f"{nm}: is it a fast strengthener (72 h, +45 kt)", drop=("lead_h", "model_change", "nhc_minus_model", "track_err"))
        for k, r in R.items():
            if not k.startswith(nm): continue
            print(f"\n{r['label']}: n {r['n']}, storms {r['storms']}, typical {r['typical']:.2f}, mean {r['mean']:+.2f}")
            for a, v in sorted(r["inputs"].items(), key=lambda t: -max(t[1]["line"]["gain"], t[1]["bins"]["gain"]))[:8]:
                print(f"  {a:18s} rho {v['rho']:+.2f} q {v['q']:.2f} bent {v['bent_fam_p'] if v['bent_fam_p'] is not None else float('nan'):.3f} pip {v['pip'] or 0:.2f} direct {v['direct']} "
                      f"line {v['line']['gain']:+.2f} ({v['line']['lo']:+.2f}) bins {v['bins']['gain']:+.2f} ({v['bins']['lo']:+.2f}) {'WORTH' if v['worth'] else ''} {'[marker]' if v['marker'] else ''}")
    OUT.write_text(json.dumps(R, indent=1, default=float))

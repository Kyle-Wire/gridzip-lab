"""Protocol 39 sandbox: synthetic network on real Bern 2019 forcing. Case 1 shield error + real shade; case 2 shade only.
    python physics/heatc2/p39_sandbox.py <forcing parquet> <out json>"""
import json, sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).parent)); from p39_shield import drivers, correct
F = pd.read_parquet(sys.argv[1]); F = F[(F.index.month >= 7) & ((F.index.month < 8) | (F.index.day <= 15)) | (F.index.month == 7)]
X, L = drivers(F.S.values, F.U.values, F["T"].values)
odd = (F.index.dayofyear % 2 == 1); even = ~odd
res = {}
for case, shield_on in (("shield_and_shade", True), ("shade_only", False)):
    rng = np.random.default_rng(39); n = 60; H = len(F)
    r = rng.normal(0, 1.0, n)                       # real shade/sun term, K per kW/m2 of lagged sun
    e = np.abs(rng.normal(0, 0.45, n)) if shield_on else np.zeros(n)   # shield error coefficient on X (K per unit X)
    shared = 2 * np.sin(np.arange(H) * 2 * np.pi / 24)
    shade = np.outer(L, r); shield = np.outer(X, e); noise = rng.normal(0, 0.3, (H, n))
    obs = shared[:, None] + shade + shield + noise; model = np.repeat(shared[:, None], n, 1)
    E = pd.DataFrame(model - obs, index=F.index); dep = E.sub(E.mean(axis=1), axis=0)
    dm = lambda A: A - A.mean(axis=1, keepdims=True)
    sh_d, sl_d, nz_d = -dm(shade), -dm(shield), -dm(noise)
    cor, C = correct(dep, X, L, odd)
    v = cor.values[even]; dep_e = dep.values[even]
    left_shield = v - sh_d[even] - nz_d[even]
    rem = 1 - np.var(left_shield) / np.var(sl_d[even]) if shield_on else None
    keep = float(np.sum(v * sh_d[even]) / np.sum(sh_d[even] ** 2))
    shade_removed = 1 - keep
    mean_change = float(np.abs((cor.values - dep.values).mean(axis=1)).max())
    peak_shield = float(np.nanmax(shield)) if shield_on else 0.0
    res[case] = dict(shield_removed=rem, shade_kept=keep, shade_removed=shade_removed, max_network_mean_change_K=mean_change,
                     peak_planted_shield_K=peak_shield, spread_before_K=float(np.sqrt(np.mean(dep_e ** 2))), spread_after_K=float(np.sqrt(np.mean(v ** 2))))
c1, c2 = res["shield_and_shade"], res["shade_only"]
res["pass"] = bool(c1["shield_removed"] >= 0.8 and c1["shade_kept"] >= 0.7 and c1["max_network_mean_change_K"] < 0.01 and c2["shade_removed"] < 0.10)
Path(sys.argv[2]).write_text(json.dumps(res, indent=1)); print(json.dumps(res, indent=1))

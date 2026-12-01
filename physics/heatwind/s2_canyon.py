"""Protocol 21, S2: how much does HeatSim's street air temperature move if the in-canyon wind is scaled by f?

HeatSim's own CanopyModel, one "standard" cell from the sandbox harness, standard day, transport off. The in-canyon
wind Ucan = Utop exp(-0.386 AR) is scaled by f by shifting m.AR after init (AR is read again only in that line;
geometry, albedo and sky view were fixed at init). Needs HeatSim (src and sandbox) on the path. CPU, ~1 min.
    PYTHONPATH=<HeatSim>:<HeatSim>/src python physics/heatwind/s2_canyon.py <out dir>
"""
import json, math, sys
from pathlib import Path
import numpy as np
from heatsim.canopy import CanopyModel
from sandbox import harness as H

out = Path(sys.argv[1]); out.mkdir(parents=True, exist_ok=True)
import heatsim.canopy as C
_louis = C.louis
FS = [0.25, 0.5, 0.75, 1.0, 1.5, 2.0]
res = {}
# mode "ucan": only the in-canyon wind scales. mode "ucan+top": the exchange between street air and the air above
# (stability factor in g_top, g_bulk) scales too, standing for a street that breathes better or worse as a whole.
for mode in ("ucan", "ucan+top"):
  for U in (1.5, 3.0):
    res[f"{mode}|{U}"] = {}
    for f in FS:
        C.louis = (lambda *a, f=f: f * _louis(*a)) if mode == "ucan+top" else _louis
        m = CanopyModel(H.layers("standard", 1, 1), 1, 1, H.INF, 120.0)
        m.init(299.0, H.Q0)
        m.AR = m.AR - math.log(f) / 0.386
        series = {}
        def rec(k, h, F, d, mm):
            if k * mm.dt >= 2 * 86400:
                hh = round(h, 3)
                series.setdefault(hh, []).append((float(mm.Ta[0]), float(d["Tcan"][0]), float(d["U_ped"][0]), float(mm.thb[0])))
        H.march(m, lambda h, k: H.standard_day(h, U=U), 72, T0=299.0, on_step=rec, init=False)
        pick = {}
        for hh in (5.0, 15.0, 21.0):
            a = np.array(series[hh]).mean(0)
            pick[str(hh)] = dict(Ta_C=a[0] - 273.15, Tcan_C=a[1] - 273.15, U_ped=a[2], thb_C=a[3] - 273.15)
        res[f"{mode}|{U}"][str(f)] = pick
        print(mode, U, f, {h: (round(v["Ta_C"], 2), round(v["U_ped"], 2), round(v["Tcan_C"], 1)) for h, v in pick.items()})
(out / "s2_canyon.json").write_text(json.dumps(res, indent=1))

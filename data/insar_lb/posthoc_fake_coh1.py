"""REPORT ONLY, post hoc: BR2 Long Beach run A's noise row with the fake coherence-1 cells left out.

Written 1 Dec 2026, after run A was graded. The graded verdict stays FAIL; nothing here changes a grade.

The artifact (insar_pipeline, branch fake-coh1): MiaplPy writes temporal coherence 1.0 as a flag, not a measurement,
at PS pixels and at pixels with no data, and the phase-linked route block-averaged those 1.0s into the graded
coherence. Cells made only of such pixels read 1.0 although their series jump.

The flag `fake_coh1`, on both grids:
  - temporal coherence >= 0.999, and
  - jump dates (|step between consecutive dates| > lambda/4, as export_lb.py counts them) above K, where K is the
    95th percentile of jump dates over the cells the benchmark would use anyway and that are not suspect:
    0.7 <= temporal coherence < 0.999 on the geocoded grid, outside the protocol's deformation mask.
K is fixed from that population before the benchmark is rerun; the rerun is the protocol's own call
(validation.noise_benchmark_row: floor 0.7, the Govorcin 2025 mask, seed 20261130, the same bins) with the flagged
cells' coherence set to NaN in memory. The project is read, never written; outputs go to <scratch>.

python -I posthoc_fake_coh1.py <project dir> <run config yaml> <insar_pipeline dir> <out dir> <scratch dir>
WSL, insar env.
"""
import json
import os
import sys
from datetime import datetime, timezone
from pathlib import Path

import h5py
import numpy as np

P, CFG, PKG, OUT, SCR = (Path(a) for a in sys.argv[1:6])
OUT.mkdir(parents=True, exist_ok=True)
SCR.mkdir(parents=True, exist_ok=True)
os.environ["INSAR_PIPELINE"] = str(PKG)
sys.path.insert(0, str(PKG.parent))
from insar_pipeline.core.config import load_config                      # noqa: E402
from insar_pipeline.processing.stack_backend import _polygon_mask       # noqa: E402
from insar_pipeline.products import deliverables as dlv                 # noqa: E402
from insar_pipeline.validate import validation as V                     # noqa: E402

WL = 0.05546576 * 1000
TC1 = 0.999
graded = json.loads((P / "validation/protocol_BR2_BR2-A/validation.json").read_text())["rows"]["noise_benchmark"]
proto = V.load_protocol(PKG / "review_2026-11-30/protocol_BR2.yaml")
spec = dict(proto["comparisons"]["noise_benchmark"])
spec.update(coherence_floor=graded["coherence_floor"], deformation_mask=graded["deformation_mask"], seed=graded["seed"])
cfg = load_config(str(CFG))


def jumps_of(path, key="timeseries", rows=128):
    with h5py.File(path, "r") as f:
        d = f[key]
        T, L, W = d.shape
        out = np.zeros((L, W), np.int16)
        for r in range(0, L, rows):
            ts = d[:, r:r + rows, :] * 1000.0
            out[r:r + rows] = (np.abs(np.diff(ts, axis=0)) > WL / 4).sum(axis=0)
    return out


# geocoded grid: the benchmark's
G = P / "mintpy/geo"
tp = dlv._product(cfg, "temporalCoherence.h5")
tc, gat = dlv._read(tp, "temporalCoherence")
vel, vat = dlv._read(dlv._product(cfg, "velocity.h5"), "velocity")
jg = jumps_of(G / "geo_timeseries_HRRR_demErr.h5")
vat = {k: (v.decode() if isinstance(v, bytes) else v) for k, v in vat.items()}
mask_path = Path(os.path.expandvars(spec["deformation_mask"]))
moving = np.asarray(_polygon_mask(mask_path, vel.shape, vat), bool)
use = np.isfinite(vel) & np.isfinite(tc) & ~moving & (tc >= float(spec["coherence_floor"]))
ref = use & (tc < TC1)
K = int(np.percentile(jg[ref], 95))
flag_g = use & (tc >= TC1) & (jg > K)

# radar grid: the points table's
z = np.load(Path(__file__).with_name("br2_a_points.npz"))
ptc, pj = z["temporal_coherence"], z["n_jump_dates"]
flag_p = (ptc >= TC1) & (pj > K)
np.savez_compressed(OUT / "br2_a_points_fake_coh1.npz", row=z["row"], col=z["col"], fake_coh1=flag_p,
                    tc_threshold=np.float32(TC1), jump_threshold=np.int16(K))

# the protocol's own call, flagged cells' coherence NaN in memory
_read = dlv._read


def masked_read(path, dataset):
    a, at = _read(path, dataset)
    if Path(path) == Path(tp) and dataset == "temporalCoherence":
        a = np.array(a, np.float32)
        a[flag_g] = np.nan
    return a, at


rows = {}
for name, patch in (("as_graded_rerun", False), ("fake_coh1_removed", True)):
    dlv._read = masked_read if patch else _read
    try:
        rows[name] = V.noise_benchmark_row(spec, cfg, SCR / name)
    finally:
        dlv._read = _read
same = rows["as_graded_rerun"]["metrics"] == graded["metrics"]


def bins(r):
    return [{k: b[k] for k in ("from_km", "to_km", "pairs", "residual_p68_mm_yr", "share_within_requirement", "reading")}
            for b in r["bins"]]


rec = {
    "REPORT_ONLY": "post hoc, written 1 Dec 2026 after run A was graded; the graded noise row and the route verdict "
                   "stay FAIL. Not a grade, not evidence for any tier.",
    "what": "BR2 Long Beach run A noise row (OPERA VA2-style) with the fake coherence-1 cells left out",
    "cause": "MiaplPy writes temporal coherence 1.0 as a flag (PS pixels; pixels with no data), not a measurement; "
             "the phase-linked route block-averaged it into the graded coherence (insar_pipeline branch fake-coh1)",
    "flag": {"rule": f"temporal coherence >= {TC1} and jump dates > K",
             "jump_definition": "dates where |LOS step from the previous date| > lambda/4 (13.87 mm), as export_lb.py",
             "K": K,
             "K_from": "95th percentile of jump dates over cells with 0.7 <= temporal coherence < 0.999, outside the "
                       "deformation mask, on the geocoded grid (the cells the benchmark uses that are not suspect)",
             "reference_cells": int(ref.sum()),
             "reference_jumps_median": float(np.median(jg[ref])),
             "tc1_cells_in_benchmark_ground": int((use & (tc >= TC1)).sum()),
             "tc1_jumps_median": float(np.median(jg[use & (tc >= TC1)])) if (use & (tc >= TC1)).any() else None,
             "flagged_geocoded_cells": int(flag_g.sum()),
             "flagged_points_of_200000": int(flag_p.sum()),
             "points_tc1": int((ptc >= TC1).sum())},
    "settings": {"coherence_floor": spec["coherence_floor"], "deformation_mask": spec["deformation_mask"],
                 "seed": spec["seed"], "limit_mm_yr": spec.get("limit_mm_yr"), "testable_to_km": spec.get("testable_to_km")},
    "rerun_reproduces_graded": same,
    "graded": {"grade": graded["grade"], "metrics": graded["metrics"], "bins": bins(graded)},
    "fake_coh1_removed": {"grade_if_it_were_graded": rows["fake_coh1_removed"]["grade"],
                          "metrics": rows["fake_coh1_removed"]["metrics"], "bins": bins(rows["fake_coh1_removed"])},
    "made": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
}
(OUT / "posthoc_fake_coh1.json").write_text(json.dumps(rec, indent=1, default=str))
print(json.dumps({"K": K, "flag": rec["flag"], "same": same,
                  "removed": rec["fake_coh1_removed"]["metrics"], "grade": rec["fake_coh1_removed"]["grade_if_it_were_graded"]}))
for b in rec["fake_coh1_removed"]["bins"]:
    print(b)

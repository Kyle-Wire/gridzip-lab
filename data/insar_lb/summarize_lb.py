"""The graded table of BR2 Long Beach run A, written by the run's chain as soon as grading ends (insar_pipeline
protocol review_2026-11-30/protocol_BR2.yaml, sha256 5685d94b...9136; docs/BRIDGED_PLAN.md A4).

python -I summarize_lb.py <project dir> <out dir> <chain log>

Reads the harness outputs (validation/protocol_BR2_BR2-A, the every-cell-counted version beside it, the A12 pair) and
writes br2_a_grades.json and README.md. Reads nothing else and changes nothing in the project.
"""
import json
import re
import sys
from pathlib import Path

P, OUT, LOG = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
OUT.mkdir(parents=True, exist_ok=True)
V = P / "validation"
GRADED = ["rate_rmse_dd", "opera_va1", "rate_bias_loo", "uncertainty_calibration", "noise_benchmark"]


def load(d):
    f = V / d / "validation.json"
    return json.loads(f.read_text()) if f.exists() else None


def short(m):
    if not isinstance(m, dict):
        return ""
    keep = {k: v for k, v in m.items() if isinstance(v, (int, float, str)) or v is None}
    return ", ".join(f"{k} {round(v, 3) if isinstance(v, float) else v}" for k, v in keep.items())


g, c = load("protocol_BR2_BR2-A"), load("protocol_BR2_BR2-A_bridged_counted")
a12f = V / "a12_pair_BR2-A.json"
a12 = json.loads(a12f.read_text()) if a12f.exists() else None
um = P / "deliverables/uncertainty_model.json"
um = json.loads(um.read_text()) if um.exists() else {}
lc = P / "deliverables/low_coherence.json"
lc = json.loads(lc.read_text()) if lc.exists() else None
log = LOG.read_text(errors="replace") if LOG.exists() else ""
nb = re.findall(r"Bridged cells: ([0-9]+)", log)
starts = re.findall(r"^(\S+)  job 1 of 1: BR2-A starts.*$", log, re.M)

rows = {}
for name in GRADED + ["pair_share", "chi_a12_pair"]:
    r = ((g or {}).get("rows") or {}).get(name) or {}
    rc = ((c or {}).get("rows") or {}).get(name) or {}
    rows[name] = {"graded": name in GRADED or name == "chi_a12_pair", "grade": r.get("grade"),
                  "metrics": r.get("metrics"), "why": r.get("why"),
                  "every_cell_counted": {"grade": rc.get("grade"), "metrics": rc.get("metrics")}}
if a12 is not None:
    # scripts/br1_pair_a12.py writes the graded version under graded_bridged_left_out and the every-cell version
    # beside it, each with "result" (until 1 Dec 2026 this read "grade"/"verdict" and printed None)
    def _a12(part):
        return {"grade": part.get("result"), "metrics": {
            "difference_mm_yr": part.get("difference_mm_yr"), "tolerance_mm_yr": part.get("tolerance_mm_yr"),
            "pair": "/".join(s["station"] for s in part.get("stations") or [])}, "stations": part.get("stations")}
    gp, cp = _a12(a12.get("graded_bridged_left_out") or {}), _a12(a12.get("reported_every_cell_counted") or {})
    rows["chi_a12_pair"].update(grade=gp["grade"], metrics=gp["metrics"], stations=gp["stations"],
                                every_cell_counted={"grade": cp["grade"], "metrics": cp["metrics"]},
                                chi_commit=a12.get("chi_commit") or "not recorded", rule=a12.get("rule"),
                                when="computed by the run's chain at grading (scripts/br1_pair_a12.py), not post hoc")
out = {"run": "BR2-A", "protocol_sha256": ((g or {}).get("protocol") or {}).get("sha256"),
       "verdict": ((g or {}).get("verdict") or {}).get("route"), "rows": rows,
       "opera_va1_bins": (((g or {}).get("rows") or {}).get("opera_va1") or {}).get("bins"),
       "step_check": ((g or {}).get("truth") or {}).get("step_check"),
       "bridged_cells_logged": int(nb[-1]) if nb else None,
       "bridged": {k: v for k, v in (um.get("bridged") or {}).items() if k != "by_class"},
       "low_coherence": lc, "warnings": (g or {}).get("warnings"), "attempts_started_utc": starts}
(OUT / "br2_a_grades.json").write_text(json.dumps(out, indent=1, default=str))

lines = ["# BR2 Long Beach, run A (insar_pipeline protocol_BR2.yaml)", "",
         "Public test site: Long Beach, California (Sentinel-1 ascending track 137, IW3, 2021-10-01 to 2025-11-15).",
         "Protocol `review_2026-11-30/protocol_BR2.yaml` (insar_pipeline PR #23), fixed 30 Nov 2026 before any SAR of "
         "the site was read, sha256 " + str(out["protocol_sha256"]) + ". One look: graded once, no tuning afterwards.", ""]
if len(starts) > 1:
    lines += ["**Restart.** Run A started " + starts[0] + ". WSL was restarted on 1 Dec 2026 at about 01:11 UTC "
              "during the SLC download (70 of 148 dates assembled), which killed it. Nothing had been processed or "
              "graded. The same run A resumed (" + ", ".join(starts[1:]) + ") from its finished steps. Verified SAFEs "
              "were kept and partial assemblies are rebuilt (the pipeline assembles in a hidden partial directory "
              "and verifies every burst before a SAFE is moved into slc/). It is still the one look.", ""]
lines += [f"**Route verdict:** {(out['verdict'] or {}).get('grade')} - {(out['verdict'] or {}).get('text')}", "",
          f"**Bridged cells:** {out['bridged_cells_logged']}", "",
          "| row | graded | grade | metrics | every cell counted |", "|---|---|---|---|---|"]
for n, r in rows.items():
    lines.append(f"| {n} | {'yes' if r['graded'] else 'reported'} | {r['grade']} | {short(r['metrics'])} | "
                 f"{r['every_cell_counted']['grade']} |")
if out["opera_va1_bins"]:
    lines += ["", "OPERA VA1 bins:", "", "| km | pairs | under 5 mm/yr | share | meets |", "|---|---|---|---|---|"]
    for b in out["opera_va1_bins"]:
        lines.append(f"| {b['km'][0]:g}-{b['km'][1]:g} | {b['n']} | {b['under_limit']} | {b['share']} | {b['meets']} |")
if lc:
    lines += ["", f"**Low-coherence cells (0.4-0.7):** {lc.get('cells')} of {lc.get('delivered_cells')} delivered "
                  f"({lc.get('share')}); stated 1-sigma by class {lc.get('stated_by_class')}."]
if out["step_check"]:
    fl = [s for s, r in out["step_check"].items() if r.get("flagged")]
    lines += ["", f"**GNSS step check (reported):** flagged over 1 mm/yr LOS: {', '.join(fl) or 'none'}."]
a = rows["chi_a12_pair"]
if a.get("stations"):
    m = a["metrics"]
    lines += ["", f"**CHI A12 pair (graded, {a['when']}):** {m['pair']}, |offset difference| "
                  f"{m['difference_mm_yr']:.2f} mm/yr against a tolerance of {m['tolerance_mm_yr']:.2f} -> "
                  f"{a['grade']}. CHI commit: {a['chi_commit']}.", "",
              "| station | km | cells | radar mm/yr | station mm/yr (MIDAS) | offset | sigma |", "|---|---|---|---|---|---|---|"]
    for s in a["stations"]:
        lines.append(f"| {s['station']} | {s['distance_km']} | {s['cells']} | {s['insar_rate_mm_yr']:.2f} | "
                     f"{s['station_rate_mm_yr']:.2f} | {s['offset_mm_yr']:.2f} | {s['sigma_mm_yr']:.2f} |")
lines += ["", "Files: `br2_a_grades.json` (this table, with the bins, step check and warnings), "
              "`br2_a_points.npz` and `br2_a_meta.json` (export_lb.py), written by the run's chain when grading ended."]
(OUT / "README.md").write_text("\n".join(lines) + "\n")
print(json.dumps({"verdict": out["verdict"], "bridged": out["bridged_cells_logged"],
                  "grades": {n: r["grade"] for n, r in rows.items()}}))

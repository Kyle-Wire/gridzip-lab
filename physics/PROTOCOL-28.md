# Protocol 28: flood cycle 1 triage (pipeline v1.0, phase 0) on DEV misses only

*Written 6 Dec 2026, about 15:00 UTC, before the script below was run. Post hoc on spent data: every number here is a

*Renumbered 6 Dec 2026 ~18:05 UTC from Protocol 26 (the ground thread merged its own Protocol 26 in PR 41 first, and heat holds 27); nothing else changed.*
lead for which fixes to build, never a verdict.*

**Why.** Kyle adopted model pipeline v1.0 on 6 Dec 2026 (project rule 10). Phase 0 of each cycle asks the compressor
and the literature which inputs carry the misses we already have, using DEV data only. For FloodSim the held-out TEST set
is every RT-2 and RT-3 site (roster and reserves); FloodSim RT-3 is scoring them now. Nothing here reads, joins or
prints a level, score or results file for any of those sites. Before any data is loaded the script drops every gauge
listed in `rt2/sites.json` or `rt3/sites.json` (checked on 6 Dec: the DEV sets below share no gauge with them).

The candidate fixes come from the 5 Dec audit (project files `model-audit/research/flood.md`, gridzip-lab Protocol 25):
a deeper carve sized by BED-1 (C1), channel roughness rising with slope (C2, Jarrett 1984), bridge form loss (C3), bank
wall friction for narrow channels (C6). This triage asks which of them the DEV misses support, and how to size the bed.

## Part A. Gauge pairs E7, E8, E9 (CHI round 4, 1D connected step, rule M′)

**Data.** `climate-home-inspection/docs/validation/walls-4/e{7,8,9}-pairs.json`, every pair with a model level
(`M.level`) and no tool error; |error| > 30 m is a tool fault and is listed, not fitted. Residual r = measured − model
(m) at the upper gauge (the library's flood convention; the CHI files store model − measured).

Gauge datum quality: `gauge-datum-quality.json` and `gauge-datum-quality-e7.json` (USGS `alt_acy_va`, `alt_meth_cd`).
**Main fit:** A9-quality upper gauges only (stated accuracy ≤ 1 ft and method not M, N or R), because Protocol 23 showed
map-read datums carry metres of the miss. **Second fit, reported:** every pair, with `datum_accuracy` and `map_datum`
offered.

**Context per pair.**
- `S`: gauged head over reach length, (measured upper level − model start level) / reach length.
- `d_bf`, `w_bf`: Bieger bankfull depth and width at the upper gauge (as built).
- `depth`: flow depth for the Jarrett term, d_bf · (Q / Q_bf)^0.3 with Q_bf from Manning on the Bieger section at S
  (n 0.035), capped at 4 d_bf. This is the model's own scale, not a measured depth.
- `width` = w_bf; `n_model` = 0.035 (CHI's step uses FloodSim's channel n).
- `glass_share`, `crit_share` from the M record (`glass`, `critical` over the number of 200 m sections).
- `ln_q`: ln of the event flow.

**Terms offered** (physlib `terms.py`, `audit_terms.py`, all existing):
`steep_roughness`, `jarrett_n`, `narrow_wall`, `bankfull_depth`, `overtopped_share`, `critical_share`, `small_river`
(plus `datum_accuracy`, `map_datum` in the second fit).

**Predicted before running** (sign of b in r = measured − model):

| Term | Sign | Why |
|---|---|---|
| `jarrett_n` | + (b near 1 if Jarrett is the whole story) | steep reaches carry more resistance than n 0.035, so the model runs low (P23 step 1b saw −0.9 to −1.9 m above 2 m/km) |
| `steep_roughness` | + | same mechanism, free coefficient |
| `narrow_wall` | 0 | the CHI step sums strips like a 2D model, so it has no wall friction either; but section widths are lidar, and the term is small; expected not to pay |
| `bankfull_depth` | − | hidden bed: less conveyance, so the model reads high |
| `overtopped_share` | + | open-ended sections spread water and read low (B9) |
| `critical_share` | + | critical sections cut backwater and read low |
| `small_river` | not known | reported |

**Guards** (as Protocol 24): folds leave out one fifth of the states at a time (seed 26); bootstrap B = 200 by upper
gauge; null 19 shuffles. A term is a **lead** if inclusion ≥ 0.8, null p ≤ 0.05 and its sign holds in ≥ 4 of 5 folds.

**What follows.** `jarrett_n` or `steep_roughness` as a lead keeps fix C2 (channel n by slope) in the cycle 1 candidate
with its sandbox B20. `bankfull_depth` as a lead keeps C1 (deeper carve). A null on both means C1 and C2 go in only on
their outside evidence and sandbox, and that is written beside them.

## Part B. BED-1: what sets a channel's departure from the Bieger curve?

**Data.** `FloodSim/benchmarks/rating/bed/results.json`, 91 non-RT gauges: measured bankfull-flow width and depth
(USGS channel measurements near Q2) over Bieger nationwide (`rW`, `rD`).

**Question.** Is one national scale (BED-1: W × 1.90, D × 2.03) enough, or does the ratio depend on drainage area,
flow per area (Q2 / A), or region (Bieger division from state)? y = ln rD (main) and ln rW (second).

**Terms** (new, in `physlib/terms.py` `FLOOD_BED`): `bed_area` b · ln A; `bed_runoff` b · ln(Q2 / A); `bed_division`
one-hot of the Bieger division (folded: the term pays only if it beats the group means guard).

**Predicted:** `bed_runoff` + (wetter regions cut deeper channels than the national curve), `bed_area` not known,
`bed_division` weak. If no term is a lead (same lead rule, folds by state), the candidate keeps one national scale
(BED-1). If `bed_runoff` or `bed_area` is a lead, the candidate's carve uses the fitted law instead, sized on these 91
gauges only, and its sandbox case is rerun with it.

**Script:** `physics/flood_triage_p28.py`. Results: `results/physics/flood_triage_p28.json`, figures in
`physics/figures/p26_*.png`, findings in `physics/FINDINGS-28.md`.

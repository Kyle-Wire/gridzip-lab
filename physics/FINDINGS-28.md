# Findings 26: flood cycle 1 triage (post hoc, spent DEV data, leads only)

Run 6 Dec 2026 (`physics/flood_triage_p28.py`, B 200, N 19), after PROTOCOL-28 was committed. Results `results/physics/flood_triage_p28.json`; figure `physics/figures/p28_triage.png`. No RT-2 or RT-3
gauge appears in either data set (checked in the script before loading).

## Part A: E7-E9 gauge pairs (1D connected step) — a null

| Fit | n | median abs miss | winner | null p |
|---|---|---|---|---|
| A9 surveyed upper gauges | 32 | 0.69 m | none | 1.0 |
| all pairs with datum fields | 40 | 0.76 m | none | 1.0 |

No offered term pays: `steep_roughness`, `jarrett_n`, `narrow_wall`, `bankfull_depth`, `overtopped_share`,
`critical_share`, `small_river` (and `datum_accuracy`, `map_datum` in the second fit). The 1D step's ~0.7 m scatter on
good gauges is not carried by slope, Jarrett roughness, bed size, bank walls or overtopping as measured here. This
agrees with E9's plateau (~0.5 m in every drop and length band): the step's floor is its section geometry, not one of
these inputs. **Consequence for the cycle:** F2 (Jarrett channel n) and F5 (bank walls) have no DEV compressor support;
they stay in the candidate only on outside evidence and their sandbox cases, and the rehearsal ablation must show they
earn their place.

## Part B: BED-1 channels against the Bieger curve — a lead

| y | n | one national scale | winner | sd before → after | sign in folds | holdout transfers |
|---|---|---|---|---|---|---|
| ln (measured / curve depth) | 91 | × 2.03 | `bed_runoff` (inclusion 1.00) | 0.56 → 0.44 | 5/5 | 4 of 5 folds (one fold ties, 7.75 vs 7.73 bits) |
| ln (measured / curve width) | 91 | × 1.90 | `bed_runoff` (1.00) + `bed_area` (0.85) | 0.63 → 0.41 | 5/5 each | 5 of 5 |

Plain least-squares laws (the sizing PROTOCOL-28 calls for, on these 91 gauges only):
- depth ratio = exp(0.967 + 0.327 ln(Q2/A))
- width ratio = exp(0.100 + 0.185 ln A + 0.417 ln(Q2/A))
with A in km² (5-95 %: 32-800) and Q2/A in m³/s per km² (5-95 %: 0.056-1.15).

Reading: channels in wetter basins (more flood flow per km²) are larger than the area-only Bieger curve says; dry
basins can be smaller than the curve. A single national scale over-deepens dry-basin channels and under-deepens wet
ones. This is Leopold-Maddock (geometry follows discharge) and Bieger's own note that discharge is the better
predictor. **Consequence:** F1 sizes the carve with these laws where the river's Q2 is known (every rating test and
gauged entry), and with the national ×1.90/×2.03 scale where it is not (CANDIDATE.md amendment A1).

Caveat (as the audit's): BED-1 ratios may be inflated where the measured section included overbank flow; in-bank
restriction (BED-2) needs USGS channel measurements the cloud cannot reach.

## Terms for after RT-3 (committed before any RT-3 level is read)

`physlib/terms.py` `FLOOD_C1`: `bed_law` (the BED-1 runoff law's extra depth over Bieger, b < 0 expected),
`wall_deficit` (F27's missing bank friction, still in the model since cycle 1's wall term failed its sandbox, b > 0)
and `cells_across`. Planted check `physics/flood_c1_planted.py`: 38 synthetic RT-like sites, b = −0.4 planted, 0.25 m
noise: recovered −0.45, null p 0.05, no false companions.

# FINDINGS-28: ground cycle 2, phase 0 and phase 1 sandboxes (8 Dec 2026)

Plan with answers fixed first: insar_pipeline `docs/CYCLE2_PLAN.md` (8561748). Seattle (BR4-A1) is DEV now; everything
here on Seattle is post hoc and report only.

## G4 compressor (`physics/ground_triage27.py`, results/physics/ground_triage27.json)

PROTOCOL-26's search with Seattle added (40 usable stations over 6 sites) and two terms fixed first: stated 1-sigma
(log) and bridged share. Fixed rule: named only with bootstrap share >= 0.6 and beating the null. **Nothing named.**
Lead: `ring_sd` (spread of point rates within 200 m) wins the magnitude search (sd 1.12 -> 0.88, null p 0.05) but is
picked in only 50 % of bootstraps. P426's 200 m spread is 42.9 mm/yr, UFDA 12.9, KTBW 8.0; east stations 0.6-2.8.
Neither new term was picked: the points table's stated sigma is the empirical-by-coherence figure, which lacks the
bridged split-half term the harness uses (17 mm/yr at P426, UFDA, KTBW).

## G2 ring check (`data/insar_br4/g2_ring_check.json`)

Fixed rule |100 m disc - 300-1000 m ring| > 3 mm/yr = "local". East: none local. Kitsap: P426, WAPO, UFDA, KTBW local,
ELSR not. Caveat: Kitsap rings themselves carry -27 to -44 mm/yr (WAPO, KTBW, P426), far beyond any plausible ground
motion there: the bridged Kitsap region holds unwrapping-like patches. ELSR's one in-window GNSS step (2022-05-13 antenna)
is already removed by the harness (-3.03 mm/yr). With the harness readings ELSR is fine (FINDINGS-27 erratum).

## Phase 1 sandboxes

| Fix | Result | Numbers |
|---|---|---|
| G1 weak-station rule (`rate_station_max_sigma_mm_yr`) | **PASS** | without: a row fails; with 5: the 3 weak stations listed, rows pass; too few testable: not testable |
| G3 flicker MLE GNSS sigma | **FAIL** (one level) | coverage 0.935 / 0.965 / 0.945 / 0.895 at 0/20/40/60 % gap; median sigma 0.32-0.33 vs empirical SD 0.32-0.36; white-only covers 0.24-0.36 |

G3 misses 0.90 by 0.005 at the 60 % gap level (200 series; binomial SE ~0.02). Rule is the rule: it does not enter the
candidate as is. It is far better than today's sigma; cycle 3 can retest with the gap handled (or a stated gap limit).

## Rehearsal sign (post hoc, Seattle spent; NOT evidence)

With G1 at 5 mm/yr, Seattle loses P426, UFDA and KTBW; within-piece pairs 16/16 (rmse 1.91), cross-water 12/12, using
the station-rate approximation (it gives 20/30 on the bridge without G1, the harness 19/28). G1 was built from Seattle,
so this cannot count as a test; only a fresh site can.

## What this points to

The Seattle miss is bad readings inside a bridged, forested region (internal unwrapping patches), not a wrong bridge and
not the GPS side. G1 makes the harness refuse to grade readings the product already calls untestable. A real fix for the
patches is upstream (unwrapping within bridged regions); a sandbox for that is cycle 3 work.

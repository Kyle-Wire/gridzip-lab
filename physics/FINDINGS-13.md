# Findings 10: method 2 (V2 Pawnee) on stable ground (protocol 13, A1, A2; 24 Nov 2026)

> **Correction (25 Nov 2026).** The "error bars about 3× too small" reading below is wrong. The table's
> `sigma_mm_yr` was MintPy's formal white-noise `velocityStd` (median 0.72), not the pipeline's stated 1-sigma.
> The stated sigma is an empirical split-half figure from far-field cells, by coherence class (median 4.75 mm/yr;
> `data/insar_m2/v2_stated_sigma.npz`, 9d4a7da). Against the 2.3 to 2.4 mm/yr seen between neighbouring cells it
> is wide, not narrow, and V2's calibration row passes (6 of 6). The lag-structure reading (temporally correlated
> noise) stands; only the comparison with the formal floor misled. Part D's sigma medians are also formal values for
> both methods. What fails V2 is the false-rate field (the OK02 patch): pair share and the noise benchmark.

Data: `data/insar_m2/v2_pawnee_points.npz` (cd9ceab). Script: `python -m physics.insar_m2 [synth|A|B|C]`;
results in `results/physics/insar_m2.json`; figure `physics/figures/p13_method2_pawnee.png` (`physics/figures13.py`).
V2 is spent data. Nothing here is evidence that method 2 passes.

## Synthetic check
- (a) null: nothing named in 5 of 5. Pass.
- (b) planted coherence slope (10 % of variance): named in 5 of 5. Pass.
- (c) planted ministack steps: FAIL. B1 as written (12 free step columns plus a line) makes the rate badly
  determined, so the rate spread rises (cut −0.9 to −1.3) with or without a plant. **B1 cannot be read**: its
  "not named" below is a broken test, not a null.

## Part A, rate field (3,000 points per sample, A2)
- Nothing named. Both samples pick grammar shapes of coherence × incidence and closure ambiguity × east, but no
  term reaches 60 % of bootstrap resamples (best 0.5 to 0.6), and the search saves 0.094 and 0.078 bits per reading
  against 0.071 and 0.058 for shuffled data (p = 0.1 both). sd 2.88 → 2.63 and 2.75 → 2.50 mm/yr (about 9 %).
- Neighbour test: structure left (p = 0.01 both): the remainder is spatially organised, and no quality or geometry
  word names it.

## Part B, series
- B2 (3 km tile common mode per date) saves bits (164 per point) but cuts the rate spread only 9 %. Not named.
- B3: within each ministack the series rises about 9 to 11 mm/yr against the reference and steps back at joins.
  This is a scene-wide sawtooth relative to the reference cell; it barely varies by point (a sawtooth term
  per point saves −2.2 bits), so it moves the common level, not the spread.
- B4 (drop the first year): per-point rates correlate with the full-record ones (r 0.97 for a winter-only fit);
  the false rates are steady, not a first-year artefact.
- Lag structure (exploratory): the typical change between two dates grows from 8 mm (1 date apart) to 14 mm (4
  years apart). The noise is temporally correlated, so the white-noise stated sigma (median 0.72 mm/yr) is about
  3× too small: the rate spread between cells 0.3 km apart is 2.4 mm/yr, between places 10+ km apart 3.0.

## Part C, GNSS (described)
Station rates relative to OK03 (radar 200 m mean / GNSS LOS, mm/yr): OK02 −7.1 / −0.4, OK04 −1.4 / +0.1,
OK05 +0.6 / −3.6 (GNSS has gaps), OK06 −0.6 / −0.1, OK07 +0.6 / −3.4.
- OK02 sits in a NW patch of about −4 mm/yr (8 km across) that the radar shows in winter-only dates too; its GNSS
  does not share it. A radar error, mechanism not named.
- OK07's GNSS drifts about 10 to 15 mm against OK03 over the first 2.7 years, while the radar ground around it,
  out to 2 km, stays with OK03. Most likely the station's own monument, not the radar (not proven).

## Reading
Method 2's misses on stable ground are (1) error bars about 3× too narrow, from temporally correlated noise, and
(2) a spatially organised false-rate field (the NW patch), which no quality, geometry or seasonal word explains.
Masking by quality would not fix it. Next: the method 1 (OPERA DISP-S1) control on the same box and dates, with
the GNSS tie off, running on THE-COW. If method 1 shows the same patch, the cause is the ground (farmland), not the
processing.

## Part D, the method 1 control (A3; data/insar_m1 at 71b575a; `python -m physics.insar_m1`)
126 shared dates. Method 1 = OPERA DISP-S1, GNSS tie off, **no weather correction**; method 2 had HRRR.
- **Method 1 is far noisier here.** Rate spread (robust sd) is 11.4 against 2.8 mm/yr. Cells 0.2 to 0.4 km apart
  differ by 8.0 against 2.3. The typical change at 120 dates apart is 46 against 14 mm. Station pairs within
  2 mm/yr: 3 of 15 against 4 of 15. Stated sigma medians are 1.41 and 0.66.
- **D1, the corner:** by the fixed rule the verdict is "ground or common physics" (m1 NW − rest −7.4 mm/yr). But
  method 1 carries a box-wide ramp and a patchwork of ±10 mm/yr tiles, and the two methods' tile maps correlate
  only r = 0.20. The compressor's cross-method term `m2_tile` was not named (bootstrap 0.3). So method 1 does not
  clearly reproduce method 2's corner; the rule's verdict is driven by method 1's own large-scale error.
- **D5, compressor on method 1:** sd 14.5 → 9.75 (inputs east/north, annual amplitude, coherence). The winner is
  `ramp` plus seasonal-amplitude and coherence shapes. Only one of them clears 60 % of resamples
  (annual_amp > 6.3 · coherence, 0.7), and the null search's p is 0.1. Neighbour test: structure left in east × north.
  Read: a long-wavelength (troposphere-like) ramp plus seasonal-ground leakage, which a weather correction and a
  GNSS tie would target.

## Reading after part D
At this rural site our own processing (method 2) beats the product the reports use (method 1, untied and
without weather correction) on every reading. V2's failure is not evidence that method 2 is worse than method 1.
Pawnee is a hard site for both. Method 1 passes our CHI checks with a GNSS tie and reference-jump handling at
urban places. So method 2's fair test is the same: CHI's checks, method 2's error bars widened for correlated
noise (as in insar_pipeline PR #21 for PS), at a fresh place, written first.

## Part E, the corner explained (A4; data 8e77a82; `python -m physics.insar_m2e`; results/physics/insar_m2_partE.json)
- **E1:** the corner is already in the series before the weather and DEM-error corrections (NW − rest −3.7 before,
  −3.2 final). The HRRR correction adds −0.4 and the DEM-error correction −0.2. Neither step makes it.
- **E2, unwrapping:** every valid point is either in the reference's snaphu component in all 375 interferograms
  (55,487 points, median rate −0.69 mm/yr) or apart from it in all 375 (5,007 points, median −3.79; 67 % of them in
  the NW). Snaphu splits each interferogram into a median of 2 components. OK02's 200 m cells are apart in all 375;
  the other five stations' cells are never apart. Among never-apart points the corner shrinks to −1.0 mm/yr
  (rule: not surviving), so the corner is the **second component, joined to the reference by MintPy's bridging**.
- **E3, compressor:** `√coherence · apart_late²` is named (bootstrap 0.8, inclusion ≈ 1, transfers 4/4, no
  look-alike). One sample only, and the whole search's null p is 0.1, so it is a strong lead, not a part A "named".
  E2's split is the cleaner evidence.

## Reading after part E
Method 2's failing rows (pair share, noise benchmark) come from one processing step: a separate unwrapping
component bridged to the reference, carrying about −3 mm/yr of false rate, with OK02 inside it. Fix candidates, to be
written as a plan before a fresh-site run:
(1) label points outside the reference's component as bridged, carry a wider stated error for them, and keep them
out of pass/fail statistics until tied ("a label, not a switch");
(2) unwrap so the components join (snaphu connectivity / tiling settings, or a stack-wise unwrapper);
(3) tie each component to its own stable anchor or GNSS station where one exists (circular for that station, so
not graded on it).

## Part F, the fresh-site test (Las Vegas BR1, insar_pipeline PR #22 plan; data/insar_lv)
Run by insar_pipeline's own protocol BR1 (written before the runs), not by this protocol; recorded here for the
ledger. Box from public facts only (7 NGL stations within 15 km of the city centre; descending 173, IW2).
- A (as now), B (snaphu CONNCOMPTHRESH 1000) and C (no bridging) all pass every graded row: pair RMSE 1.1 mm/yr,
  pairs within 5 mm/yr 21/21, bias +0.04, uncertainty calibration 7/7, noise benchmark worst bin 2.05 mm/yr; CHI's
  A12 two-station check 1.54 vs 1.64 allowed. A is adopted (plan's tie rule).
- Las Vegas has essentially no bridged ground (38 valid of 537,526; no numbered region), and A, B and C differ by at
  most 0.003 mm/yr. So the site shows the bridged rule does no harm; it cannot show it helps. A site with real
  bridged ground is still needed for that.
- No compressor search was run on Las Vegas: its rates are real ground motion, not errors, and with every row
  passing there is no error target. The tables are kept for a later error study.

## Part G, Pawnee V2 rerun with the bridged fix (26 Nov; data/insar_m2/fix_rerun, figure p13_pawnee_fix.png)
Run on THE-COW by insar_pipeline's PR #22 code, MintPy onward on V2's own stack (rates unchanged). 12.3 % of valid
cells are bridged (2 regions); all 77 cells at OK02 are bridged, so OK02 is labelled and left out of grading.
Rate RMSE 5.70 (marginal) -> 4.83 (pass); pair share 8/15 -> 6/10 (still fails); noise benchmark 7.75 (fails; it
counts every cell by the protocol); bias and calibration pass. The fix does what it should at OK02, and V2 still fails
on two rows that are not bridged ground. Remaining pairs involve OK04, OK05 (GPS on 57 of 127 dates) and OK07.
A first look (not a test) at the station residual series shows per-ministack offsets that move together across
stations (e.g. batch 9 about -6 mm, batch 12 about +5 to +7 mm), so the ministack joins are the next suspect.

## Part H (A5), a fading (sawtooth) term on what is left (26 Nov; results/physics/insar_m2_partH.json)
- H0 synthetic: null names nothing 5/5; a planted sawtooth rate bias is named 5/5. The test works.
- H1: **not named.** The fading term enters both samples (as `sawtooth`, and in grammar shapes with ref_dist), but
  its bootstrap share is 0.2 to 0.4 (rule 0.6); the search saves 0.053 and 0.045 bits per reading against 0.028 and
  0.024 for shuffled data (p = 0.1 both); sd 2.75 → 2.50 and 2.63 → 2.50 mm/yr. Spatial structure is still left
  (neighbour p = 0.01) and no quality, geometry or fading word names it.
- H2 (5 stations, described): station sawtooth against residual-rate deviation, r = −0.35. OK04's 200 m circle has
  only 4 valid non-bridged points.
- Reading: the fix removed the one cause we could name (bridged ground). What is left on V2 is spatially organised,
  modest (about 2.5 mm/yr spread) and not named by any term we have; the pair failures hang on OK04/OK05/OK07, one with
  a short GNSS record and one earlier suspected of monument drift. V2 is spent data and is not tuned on further;
  Houston (fresh, with real bridged ground) is the test that counts.

## Part I, Houston BR1 run A (26 Nov run, read 30 Nov; data/insar_hou, figure p13_houston.png)
- Run A fails: pairs 17/28, uncertainty 6/8, noise 9.86 fail; RMSE 5.61 marginal; bias −0.97 and CHI A12 pass.
- Only 901 bridged valid cells (0.16 %), none at a station: Houston cannot test the bridged fix either (A3 stop rule;
  B and C not run). The fix is so far shown only at Pawnee OK02.
- Seven of eight stations sit within about 2.5 mm/yr of the satellite (relative to the station median). NETP is the
  outlier: GPS says it sinks about 6 mm/yr less than the station middle, the radar says its 2 km surroundings sink a
  little more (rings 0.2/0.5/1/2 km: 2.6, 4.5, 5.1, 5.6 against about 7 to 8 at the central stations). TXTG (79 GPS
  dates) is next at about 4. A disagreement that spans the whole 2 km ring is not a radar speckle effect; the
  station's mount (for example an anchor below the compacting layers) and its record are the first thing to check.

## Part J. Long Beach, run A (protocol BR2, one look, 1 Dec 2026)

Rules fixed beforehand (insar_pipeline PR #23, protocol_BR2.yaml sha256 5685d94b...9136; deformation mask from
Govorcin et al. 2025, Zenodo 10.5281/zenodo.11154177, CC-BY 4.0, sha256 cc2afa4a...a6f3). Sentinel-1 ascending
track 137, 148 dates, 8 public NGL GPS stations. Data: `data/insar_lb/` (written by the run chain itself, cd57dc3).
Figure: `physics/figures/p13_long_beach.png` (`figures13g.py`).

| row | result | grade |
|---|---|---|
| rate RMSE | 1.83 mm/yr | pass |
| OPERA VA1 station pairs | 28/28, both bins | pass |
| bias | +0.06 mm/yr | pass |
| uncertainty calibration | 8/8 | pass |
| VA2 noise (coh >= 0.7, mask) | 7 of 8 bins; worst 5.045 at 20-50 km | **fail** |
| old pair_share (report only) | 28/28 | - |
| CHI A12 pair (LBCH/HBCO) | 4.12 vs tolerance 1.72 (computed by the run's chain at grading) | **fail** |

**Verdict: fail on the record** (every graded row must pass on run A). 38,128 bridged cells, none at a station;
14.2 % of delivered cells are low-coherence (0.4-0.7, labelled). LBC2 is flagged by the GPS step check (1.03 mm/yr).

**Artifact found after the look (post hoc, not a regrade).** 8,589 of 200,000 exported points (4.3 %) carry temporal
coherence >= 0.999 yet show a median 64 jump dates and a 17.5 mm series spread. Real coherence-1 cells would be
smooth; these are fake "perfect quality" scores, most likely a phase-linking fallback that writes 1.0 when the
estimate fails. They concentrate on a striped east edge (columns 727-762) but appear across columns 136-762, and the
coherence >= 0.7 rule cannot remove them. An unmasked approximation of the noise row gives 20-50 km p68 = 5.25 with
them and 4.50 without (about -0.75). Removing a GNSS plane made the approximation worse, but it includes masked
ground, so that is not conclusive. Next: root-cause and fix in insar_pipeline with a test, pre-register the fix, and
run one fresh site.

**Follow-up, 1 Dec (all post hoc, report only; the verdict stays fail).**
- Fake coherence cause (THE-COW session, insar_pipeline PR #24, 4 tests that fail on main and pass with the fix): MiaplPy writes temporal coherence 1.0 as a flag for PS pixels and for no-data pixels (1.07 M zero-amplitude pixels east of the IW3 swath); our route block-averaged those flags into the graded coherence. Fix: no-data counts 0, PS pixels left out, PS-only cells NaN. Flag `fake_coh1` (coh >= 0.999 and > 56 jump dates, the 95th percentile elsewhere) in `data/insar_lb/br2_a_points_fake_coh1.npz`. Noise row rerun with the protocol's own settings and those cells removed (`posthoc_fake_coh1.json`): every bin under 5.0, 20-50 km 3.957 (was 5.045).
- A12 cause (this session, from `br2_a_points.npz`): the radar side matches (500 m medians -0.44 and 2.59, as A12 read). The GNSS side uses NGL MIDAS rates over each station's whole record (LBCH 25.93, HBCO 24.82 LOS), while the radar covers 2021-10 to 2025-11. Over the radar's own dates (step-corrected LOS series, line + annual fit) the GNSS rates are LBCH 22.85 and HBCO 26.48. That flips the GNSS difference from +1.10 to -3.63, so D = -3.02 - (-3.63) = about 0.6, inside 1.72. Both stations sit on producing oil fields (Wilmington, Huntington Beach), where rates change over years, so a whole-record rate is the wrong comparison. Proposed for the next site, before data: A12 reads GNSS over the radar's dates, as VA1 already does, and the tolerance states the GNSS sigma explicitly.

## Part K. San Francisco, run A (protocol BR3, one look, 2 Dec 2026)

Rules: PROTOCOL-13 A7 + A8 (insar_pipeline br3-sf on PR #24, protocol_BR3.yaml sha256 85c95f9b...9869). Sentinel-1
ascending track 35 IW2, 144 dates, 6 NGL stations, Govorcin 2025 mask. CPU only, started 1 Dec 8:47 PM ET. Data
`data/insar_sf/` (written by the run chain, ef751eb). Figure `physics/figures/p13_san_francisco.png` (`figures13h.py`).

**Verdict: not reached (no pass).** The bay split the land into separately unwrapped pieces: Marin (reference, TIBB),
San Francisco (CADY, CCSF, SBRB, UCSF) and the East Bay (EBMD), plus small ones. 1,854,788 of 2,273,479 delivered
cells are bridged. Rule A7.5 (from Pawnee, PR #22) keeps bridged cells out of grading unless tied, so only TIBB had a
gradeable value and the GPS rows (RMSE, VA1 pairs, bias, calibration, A12) were all "not testable".

| row | graded | every cell counted (report only) |
|---|---|---|
| VA1 pairs | not testable (0) | 15/15 pass |
| rate RMSE | not testable | 1.82 pass |
| bias | not testable | -0.28 pass |
| calibration | not testable | 5/6 marginal |
| VA2 noise | **pass**, worst 2.30 | pass |
| A12 CCSF/UCSF | not testable | -0.50 vs 1.60 pass |
| fake coherence guard | 0.000 % (PR #24 fix works) | - |

GPS step check flags CADY (-1.61) and EBMD (-4.02); SBRB's record ends 2023-10-31. Low-coherence cells 27.8 %.

**Research before any change (Kyle's fix loop, 2 Dec):**
- OPERA picks the reference in "the largest unwrapping connected component with γt > 0.95" (Staniewicz et al.,
  arXiv 2511.12051 Sec. III-E; DISP-S1 ATBD JPL D-108765 Rev A Sec. 2.13). MintPy's bridging tree starts "from the
  largest reliable region" (Yunjun et al. 2019, Comput. Geosci. 133, Sec. 3.1.1). Our reference landed in the
  third-largest piece (Marin, about 18 % of cells), against both.
- MintPy bridging assumes the jump between neighbouring pieces is under half a cycle and calls it "well suited for
  ... islands". Its GNSS check covered only the unbridged reference island, so whether bridges hold is not shown there.
- OPERA's validation masks by water, coherence and phase similarity; it does not say pieces are excluded.
- A bridge error is one integer-cycle offset per piece per interferogram, so it is constant in space within a piece.
  Station pairs inside one piece are therefore free of it. Here, A12 (CCSF/UCSF) and 6 of 15 VA1 pairs lie inside
  the San Francisco piece, yet the rule set them aside.

**Proposed for the sandbox (not adopted):** (1) the reference goes in the largest piece (OPERA/MintPy), with the most
rate stations used to break ties; (2) station pairs inside one piece are graded whatever the piece; (3) pairs across
pieces form a separate "bridge" row, so a wrong bridge fails out loud instead of being hidden. Sandbox first: a
synthetic bay with three pieces and a planted one-cycle bridge error must fail row 3 and pass rows 1-2; a correct
bridge must pass all three. Only then a fresh real site.

**Compressor, part K (report only).** New physlib term `bridge` (physlib/insar.py, INSAR_GNSS): one rate offset per
water-split piece, p_a − p_b. On San Francisco's 15 station pairs (radar 200 m mean minus step-corrected GNSS LOS over
the radar's dates, `data/insar_sf/br3_a_station_gnss.npz`), it takes the residual sum of squares from 119.4 to 25.9.
The fitted offsets are +4.37 (San Francisco piece) and +4.10 (East Bay piece) mm/yr against the Marin piece. The two
non-reference pieces agree within 0.3 mm/yr, so the bridge across the bay between them holds. Marin holds one station
(TIBB, residual −4.06 from the median), so a Marin bridge error and a TIBB station error cannot be told apart. With
the reference moved to the largest piece (the sandbox rule, insar_pipeline PR #25), TIBB's pairs would form the bridge
row and sit near 4.4 mm/yr, inside VA1's 5 mm/yr but close to it.

**Calibration miss, post hoc (San Francisco regraded under the PR #25 rule, `data/insar_sf/posthoc_components/`).**
Bridges 9/9 pass. The uncertainty row fails 2 of 4: CADY −2.66 against a limit of 1.82, UCSF +2.12 against 1.77.
Two separate things found:
1. **The row's limit is too tight by construction.** The limit is 1.96·√(s_insar² + s_gnss²) of the station alone.
   It leaves out the error of the offset that the leave-one-out step estimates from the other stations. A Monte Carlo
   with SF's own stated sigmas, 4 stations and *correct* sigmas gives 86.8 % coverage, not 95 %. The pass bar is 90 %,
   so a station set whose sigmas are right would still fail often. Adding the offset term, var = Σ s_j² / (n−1)²
   over the others, restores 95.0 %. Rule fix to sandbox: add that term.
2. **There is a real miss as well.** With the term added, CADY (−3.4 vs 2.6) and UCSF (+3.0 vs 2.6) still fall
   outside. CADY−UCSF differ by about 4.8 mm/yr against a stated pair sigma of about 1.3. Candidates: CADY's GNSS step
   correction moves its rate by −1.6 mm/yr, and UCSF is a mast on a roof (a building mount; A6 covers only
   extensometers). Point-versus-cell representativeness is not in the stated sigma either.

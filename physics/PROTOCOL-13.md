# Protocol 13: what our own InSAR processing (method 2) is missing on stable ground, V2 Pawnee (written 24 Nov 2026, before the search ran)

> Written and run as "Protocol 10" on branch claude/project-thread-dtcz3g (24-26 Nov 2026). Renumbered 13 on 26 Nov
> because main took protocols 10-12 in the meantime; nothing else changed.

**Why.** Kyle (24 Nov, 11:57 AM ET) wants the insar_pipeline's own processing ("method 2": MiaplPy phase linking,
snaphu, MintPy) to pass, since it is finer and more flexible than OPERA DISP-S1 ("method 1"), which passes. V2 at
Pawnee, Oklahoma, a stable-ground test site, is graded FAIL in insar_pipeline PR #20 (`results/D49/V2.yaml`):
noise_benchmark 7.75 mm/yr, pair share 8/15, rate RMSE 5.7, false-movement caveats; bias, series RMSE and
uncertainty calibration pass. This protocol asks which named mechanism makes the false rates, so the fix can be
written down and tested on a fresh site.

**Data.** `data/insar_m2/v2_pawnee_points.npz` (cd9ceab; README there). 200,000 MintPy cells, 127 dates
(2021-10-01 to 2025-11-03), ministacks of 10, six GNSS stations OK02 to OK07 with 77 to 81 cells within 200 m.

**Seen before this was written:** the README and meta.json; the per-point rate percentiles (median −1.5, 5–95 %
−12.3 to +6.7 mm/yr, sd 6.4), stated sigma percentiles (5/50/95 %: 0.44/0.72/0.99 mm/yr) and the per-date
ministack index. No relation between rate and any covariate, and no station series, has been looked at.

V2 is spent data (graded). Nothing here is evidence that method 2 passes. It names suspects; the fix is tested
only on a fresh site under insar_pipeline's own plan.

## Part A: the rate field (space)

- Target: y = rate_mm_yr per point. Stable ground, so the truth is about 0 up to the GNSS frame; whatever the
  formula takes out is a candidate error. Grid 0.05 mm/yr, robust coding.
- Sample: 20,000 points drawn at random (seed 10) from the valid points (finite rate, in the connected-component
  mask). The same search is repeated on a second, disjoint 20,000 (seed 11): a term counts only if it is named on both.
- Blocks and groups: 3 km tiles on lat/lon. Bootstrap by tile, B = 20; null search with tile-blocked shuffles, N = 9.
- Folds: west half → east half, east → west, south → north, north → south.
- Library (fixed now; each is a free slope unless said):
  - quality: `coherence` (temporal coherence), `ps_share` (ps_fraction), `amp_disp`, `outside_comp`
    (n_ifgrams_outside_component / 375), `closure_amb` (n_triplets_nonzero_ambiguity, log1p), `jumps` (n_jump_dates);
  - geometry: `height` (DEM height minus its mean), `incidence`, `ref_dist` (distance to the reference cell, km),
    `ramp` (east and north, 2 columns), `ramp2` (quadratic in east and north, 3 columns);
  - season: `annual_amp` (annual amplitude, mm).
- Grammar on (physlib v2), so shapes of these inputs are searched too.

## Part B: the series (time), the mechanisms a rate field can't name

For every sampled point, the line + annual fit is compared with richer fits, each adding one named piece. The
reading is the spread (robust sd) of the fitted rate across points, and its bits saved over the plain fit
(Gaussian, summed over points, with the parameter cost 0.5 log2(127) per extra coefficient per point).

- B1 `ministack steps`: one offset per ministack join (12 steps). Tests the MiaplPy sequential-estimator join bias.
- B2 `common mode`: subtract, per date, the median over all valid points of the 3 km tile (long-wavelength
  atmosphere or orbit left in every date).
- B3 `fading`: rate fitted on each ministack alone (10 dates), then the spread of those short rates around the
  whole-record rate. A phase-linking (fading-signal) bias shows as short rates that are biased in one direction,
  more strongly for low coherence and distributed scatterers.
- B4 `late start`: rate from 2022-10 onward only (drops the first year).

## Part C: the GNSS stations

Per station: radar series (200 m mean) minus the GNSS LOS series. The rate of that difference, and how much of it the
B1, B2 and B4 corrections take out. Six stations, so this is described, not gated.

## Readings, fixed now

- **A named.** A term is named if it is in both samples' winners, transfers on at least 3 of 4 folds and is picked in
  at least 60 % of bootstrap resamples. Its share of the rate variance is reported.
- **B named.** A B piece is named if it saves bits on average per point and cuts the robust sd of the rates by at
  least 20 %.
- **Unnamed.** The neighbour test on A's remainder says how much structure is left.
- **The headline is a ledger:** the rate sd at the start; the sd after each named piece (A first, then B); what is
  left. Expected (stated now, may be wrong): B1 or B3 (the phase-linking side) carry most of it, because OPERA, whose
  phase linking re-references differently, passes the same checks.

## Synthetic check first

On the real covariates and the real date list, with noise from a plain fit's residual:
- (a) no planted term in A: nothing named in at least 4 of 5 seeds;
- (b) planted `coherence` slope worth 10 % of the rate variance: named in at least 4 of 5;
- (c) planted ministack steps of 2 mm sd in B: B1 cuts the rate sd by at least 20 % in at least 4 of 5.

## Limits, stated now

- One site, one track, one season mix. Pawnee is rural Oklahoma (farmland), so distributed scatterers dominate;
  an urban site may behave differently.
- The full-resolution PS layer is mapped by look cell, so `ps_share` is a cell share, not a pixel flag.
- No land cover or soil moisture is in the table; `annual_amp` stands in for the seasonal ground.
- Nothing here changes insar_pipeline. Any fix goes through its own plan, written first, and a fresh site.

## A1 (24 Nov 2026, after parts B and C and a first timing run, before the synthetic check and part A)

**Seen by then:** parts B and C in full (results/physics/insar_m2.json), a 3,000-point timing run of part A
(no bootstrap; quality and geometry terms cut the rate sd only from 2.88 to 2.63 mm/yr, neighbour test p = 0.01),
and exploratory looks at the station rings, the 4 km tile map, a rate variogram and the series' lag structure.

**Change:** a 20,000-point search with bootstrap and null takes about 2.5 h per sample on this CPU. Part A now
uses 6,000 points per sample (seeds 10 and 11, disjoint), bootstrap B = 10 by tile, null N = 9. The readings
are unchanged.

## A2 (24 Nov 2026, same day, before any synthetic or part A result was read)

The 6,000-point run was killed for memory (the grammar's product terms on 15 GB) before it printed anything.
Part A and the synthetic check now use 3,000 points per sample. Nothing else changes.

## A3, part D: the method 1 control (24 Nov 2026 evening, written before any m1 value was computed here)

**Seen by then:** `data/insar_m1/README.md` (71b575a), including its untested first look: m1 rate 5–95 % −19.8 to
+29.7 mm/yr, median coherence 0.57, station series 11–17 mm RMS off GNSS. No m1 map, pair or station rate has
been computed. Confounds stated now: m1 had no weather correction (m2 had HRRR), and m1's rate is re-fitted after
CHI's reference-jump handling (A11, A17, A19).

**Readings, fixed now (same windows for both: dates in both tables):**
- **D1, the corner.** Using the same regions as before, NW (east < −4 km, north > 4 km) against the rest (east > −2 km, north < 4 km), take the
  median rate of each and difference them. "Ground or common physics" if m1's NW − rest ≤ −2 mm/yr; "our
  processing" if |m1 NW − rest| < 1 mm/yr; otherwise "unclear". Also the correlation of the two methods' 1 km
  tile maps.
- **D2, stations.** Rate of each station's 200 m radar series minus its GNSS LOS, relative to OK03, both methods,
  on the shared dates. The reading is the share of the 15 pairs within 2 mm/yr.
- **D3, error bars.** Stated sigma (median) against the rate spread between cells 0.2 to 0.4 km apart.
- **D4, lag structure.** RMS change at lags of 1, 10, 40 and 120 dates, with each date's median removed.
- **D5, compressor.** `physlib.insar.INSAR_RATE` on m1's rates, for the terms its table supports (coherence,
  incidence, ramp, ramp2, annual_amp, jumps), 3,000 points, B = 10 and N = 9, as in part A. Plus a cross-method
  term `m2_tile`: method 2's 1 km tile median at each m1 cell. If it is named, the two methods share the
  structure.

## A4, part E: the corner, with processing records (25 Nov 2026, written before these files were read here)

**Seen by then:** the export's README (8e77a82). Its first look said the HRRR correction's own rate runs −0.55 to
+0.37 mm/yr (5th to 95th percentile), and the median count of interferograms apart from the reference is 3 of 375.
Also corrected by then: the stated sigma reading (FINDINGS-13 correction).

**Readings, fixed now (valid points; NW and rest regions as in D1; target = the rate):**
- E1, which step makes the corner. NW − rest, taken of the rate from (i) the series before both corrections,
  (ii) the HRRR correction alone, (iii) the DEM-error correction alone (before − final − HRRR), and (iv) the final
  series. A step "makes the corner" if its own NW − rest is at least half of the final value, with the same sign.
- E2, unwrapping. New terms: `apart` (n_ifgrams_apart / 375) and `apart_late` (the share of the point's apart
  interferograms in the second half of the record). Plus the rate made only by the interferograms where the point is
  apart: the rate of the final series minus the rate re-inverted with those interferograms dropped is not
  available here, so the proxy is the corner's NW − rest inside the points with `apart` = 0. If the corner stays
  (at least half) among points never apart, unwrapping islands are not its cause.
- E3, compressor. `INSAR_RATE` plus `hrrr_rate`, `dem_rate`, `apart` and `apart_late` on 3,000 points, with
  B = 10 and N = 9, as in part A.

## A5, part H: what is left after the bridged fix (26 Nov 2026, written before part H's terms were computed)

**Seen by then:** the fix rerun (data/insar_m2/fix_rerun, FINDINGS part G): pair share 6/10 and noise 7.75 still fail;
the failing pairs involve OK04, OK05, OK07. A first look at the station residual series (radar − GNSS) per
ministack showed offsets that move together across stations. Part B3 had seen a scene-wide sawtooth (series rise
within each ministack and step back at joins), which "barely varies by point" by its per-point sawtooth bit count.

**New term (physics: the fading-signal bias of phase-linked short-baseline stacks, whose size varies with land cover and
soil moisture, so a rate bias that follows a per-point sawtooth amplitude).** `sawtooth`: for each point, the
coefficient on the scene's sawtooth pattern P(t) in a fit of the point's residual (series minus its own whole-record
[1, t, sin, cos] fit) on P. P is built from the valid non-bridged points: take the median residual on each date, and
within each ministack keep only its straight-line part (a ramp per ministack, the sawtooth). P is orthogonalised against
[1, t, sin, cos], so the amplitude is not a function of the point's fitted rate by construction.

**Readings:**
- H0, synthetic: plant `k · sawtooth` (10 % of variance) on permuted rates; must be named in ≥ 4 of 5. A permuted null
  must name nothing in ≥ 4 of 5. If H0 fails, H1 is not read.
- H1, compressor: `INSAR_RATE` + `sawtooth` on the fix rerun's rates, non-bridged valid points only, two disjoint
  3,000-point samples, B = 10, N = 9. Named by the usual rule (both samples, bootstrap ≥ 0.6, ≥ 3 of 4 folds).
- H2, stations (described, 5 stations, no test): each station's 200 m mean `sawtooth` against its radar − GNSS
  residual rate minus the five-station mean.

## A6 (post hoc, 30 Nov 2026): stations on a borehole extensometer are not rate stations
Written after Houston A was graded. NETP's antenna is on an HGSD borehole extensometer (USGS SIR 2012-5211 Table 1;
HGSD 2019 Annual Groundwater Report, Appendix B), so it follows the deep anchor, not the ground surface. Houston A is
reported both ways (data/insar_hou README "A6, post-hoc"); the as-fixed grades stay the grades of record.

## A7, the next fresh site (30 Nov 2026, written before that site is chosen or any of its data is read)
Seen by then: Houston A (fails, NETP), its A6 regrade, and the noise-row variants (data/insar_m2/noise_variants,
c209b2a), including the OPERA DISP-S1 VA2 text (github.com/OPERA-Cal-Val/calval-DISP README): VA2 is defined on
negligibly deforming ground, with deforming areas and cells of average coherence ≤ 0.7 masked first; threshold 5 mm/yr
over 0.1 to 50 km.
1. **Stations:** A6 applies from the start: a station whose antenna is on a borehole extensometer, by public
   metadata read before the run, is not a rate station. Mount unknown means the station stays.
2. **Noise row (VA2 as OPERA defines it):** cells with coherence ≥ 0.7, on ground outside a deformation mask fixed
   before the run from public, independent sources (a published subsidence or landslide map, or none if the site
   has no known deformation; never from our own rates). If the run has no average interferometric coherence layer,
   temporal coherence ≥ 0.7 is used and the report says so.
3. **No hiding cells:** the product still delivers every cell above its delivery floor (0.4). Cells between the
   delivery floor and 0.7 carry a "low coherence" label and their own stated sigma; the uncertainty-calibration row
   covers every delivered cell, so the noisier cells are graded by whether their error bars hold.
4. **Deforming ground:** graded by the GNSS rows (pair share, RMSE, bias, calibration), as OPERA does with VA1.
5. **Bridged:** as in insar_pipeline PR #22 (labelled, own sigma, out of grading unless tied).
6. **Site choice criteria (picked by these, then fixed):** at least 6 rate stations after rule 1, with ≥ 2 years of
   GNSS in the window; some ground with no known deformation for VA2; water or other gaps likely to split snaphu
   components; public data only, nothing from Kleinfelder; not Pawnee, Las Vegas or Houston.
7. **Pass:** every graded row passes on run A. One look; no tuning on the site afterwards.
8. **Pair rule (Kyle, decision card 30 Nov 2026, 2:17 PM ET: "Switch to OPERA's rule"):** the graded pair row is OPERA
   VA1 (station-pair double differences within 50 km, 5 km bins, about 68 % under 5 mm/yr per bin; arXiv 2511.12051
   v2 Sec. V). The old pair_share is reported only. GPS rates are step-corrected (NGL steps file) first, as OPERA does.

## A8, the San Francisco site (1 Dec 2026, written after Long Beach part J and before any San Francisco data is read)

Kyle, 1 Dec 2026, 2:36 PM ET: "Please start the InSAR San Francisco run when you have time and after compaction."
Rules 1-8 of A7 hold, with these changes. Each is fixed by what Long Beach showed, not by San Francisco.
1. **Code:** insar_pipeline at the head of PR #24 (fake coherence-1 fix: no-data pixels count 0 in the block
   average, PS pixels are left out, and a cell made only of PS pixels is NaN and not graded), pinned by commit in the
   protocol file.
2. **A12 pair (both offsets from GNSS over the radar's dates):** each station's GNSS rate is fitted to its
   step-corrected line-of-sight series over the radar's first to last date (line + annual), as VA1 already does.
   NGL MIDAS whole-record rates are reported alongside, not graded. The tolerance prints each sigma it uses, GNSS
   included.
3. **A12 runs at grading, from the run's own chain,** and its CHI commit is recorded.
4. **Fake-coherence guard (report only):** the share of delivered cells with coherence >= 0.999 and more than 56 jump
   dates is printed. A share above 0.5 % is called out on the chart. It does not change a grade.
5. **Site:** San Francisco Bay, one Sentinel-1 track, picked by A7.6 from public data only. The track, box, stations
   (A6 applied), the public deformation mask and its source (it must allow commercial use) are written into
   insar_pipeline review_2026-12-01/protocol_BR3.yaml. Its sha256 is recorded here before the first SLC is downloaded.
6. **Pass:** every graded row passes on run A. One look.

**A8.5 fixed (1 Dec 2026, before any SLC download):** insar_pipeline branch br3-sf (on PR #24 head ef7427b),
`review_2026-12-01/protocol_BR3.yaml` sha256 85c95f9b5af0ffb05c2e272de50c284428f053b4846924b9dc839e0806689869.
Sentinel-1 ascending track 35 IW2, box [-122.535, 37.6564, -122.2538, 37.9209], 2021-10-01 to 2025-11-15 (144 dates).
Rate stations CADY, CCSF, EBMD, SBRB, TIBB, UCSF (MHDL dropped by A6: borehole casing per its SOPAC site log; CADY
and CCSF have no site log and stay). A12 pair CCSF/UCSF. Mask: Govorcin et al. 2025 CA_VLM.tif (Zenodo
10.5281/zenodo.11154177, CC-BY 4.0), |VLM| > 2 mm/yr grown 300 m. CPU only.

## A9, the Seattle site (2 Dec 2026, recorded before the first SLC download)

Kyle, 2 Dec 2026, 12:23 PM ET: "go for it and please clear storage where needed."
Fix loop followed (Kyle, 2 Dec): San Francisco's no-verdict (part K) -> research (OPERA, MintPy) -> sandbox bay test
(insar_pipeline PR #25, 9 tests) -> this real site. Rules A7 and A8 hold, plus PR #25 switched on:
`reference_largest_component` (the reference sits in the largest unwrapped piece) and `bridged_grading: components`
(station pairs graded within each piece, plus a graded bridge row across pieces with VA1's limit; a failing bridge
fails the route).
- insar_pipeline branch br4-seattle (f07e6b2), `protocol_BR4.yaml` sha256
  cc3c88ecba27e43b5bda10920070334488c4f345da6f06ca1c7f891111ee546c.
- Run config `exp_br4_seattle_asc137_a.yaml` sha256 ced92106865eb89a00f5eac953e0742aee6ba310d89764a3578685b4094bbbef.
- Mask `seattle_deformation.geojson` sha256 082c71c86e1e7ca4bbccf1dba931964438e45ab60066c5db72c196b5dbce1e93.
Pass: every graded row passes on run A, one look. Site and station details are in the protocol file.

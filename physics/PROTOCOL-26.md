# Protocol 26: ground (InSAR method 2) cycle 1 triage, pooled over the five spent sites (6 Dec 2026)

*Written 6 Dec 2026 before any number below was computed. Thread "Run ground cycle 1 triage". Pipeline v1.0
(project rule 10), phase 0: triage on spent (DEV) outputs only. Nothing here is a test; every reading is report-only.*

**Why.** Method 2 (insar_pipeline MiaplPy -> snaphu -> MintPy) must pass before ground launches. Five sites have been
graded and are spent: Pawnee V2 (fix rerun), Las Vegas BR1-A, Houston BR1-A, Long Beach BR2-A, San Francisco BR3-A.
Fixes already made (bridged label PR 22, VA2 noise row PR 23, fake coherence PR 24, bay rule PR 25, calibration
offset term PR 26, A6 extensometer rule, A12 over radar dates) each came from one site. Cycle 1 needs the misses that
are **left** under today's rules, pooled across sites, so the fixes are chosen from the pattern, not the last site.
Seattle BR4 died in MintPy's inversion (memory) on 4 Dec before grading; its GNSS comparison is unread and it is not
used here in any way.

**Seen before this was written:** FINDINGS-13 parts A to K; the READMEs of data/insar_{m2,lv,hou,lb,sf}; the
noise-variant table (data/insar_m2/noise_variants); per-station counts of finite radar and GNSS dates. No station
residual series has been computed in this thread.

## Part 1: the sites under today's rules (regrade table, report only)
Per site, from the committed points tables: OPERA VA1 (station-pair radar minus GNSS double-difference rates within
50 km, bins 0-10 and 10-50 km, pass if >= 68 % of pairs per bin are under 5 mm/yr), rate RMSE over pairs, LOO bias,
calibration with and without the PR 26 offset term, and the VA2 noise row where the committed files give it.
Rules applied: A6 (NETP out), bridged-out (Pawnee OK02 out), San Francisco under the bay rule (pairs within a piece,
bridge row across pieces). Rates: line + annual fit of each series over dates where both radar and GNSS exist.

## Part 2: what is left at the stations (compressor)
Target: per station s, r_s = rate(radar 200 m mean - GNSS LOS) minus the median of r over the stations of its site
(its piece, at San Francisco). Two readings:
- **2a, magnitude:** y = |r_s| (mm/yr). Terms (per station, computed from the committed tables only):
  `gnss_gap` (1 - share of radar dates with GNSS), `gnss_noise` (robust sd of GNSS LOS about its line + annual fit),
  `radar_noise` (same for the 200 m radar mean), `ring_sd` (robust sd of point rates within 200 m), `ring_contrast`
  (|200 m mean rate - 200 m to 1 km annulus mean rate|, a representativeness term), `low_coh` (1 - median temporal
  coherence within 200 m), `resid_annual` (annual amplitude of the radar - GNSS series; building or thermal mounts),
  `ref_km` (distance to the reference cell), `mount` (1 for a station whose mount an earlier thread read as building
  or deep-anchored: NETP extensometer, UCSF rooftop; 0 otherwise; flagged as not re-verified here).
- **2b, signed:** y = r_s with the signed terms `ring_signed` (200 m mean - annulus mean) and `saw` (the residual
  series' coefficient on its site's ministack sawtooth pattern, physlib.insar.sawtooth_amplitude).
- Library: the terms above plus two decoys (site offsets, a noise column). Grammar off (n is about 34). Bootstrap
  by site, B = 30; null by permutation within site, N = 19.
- **Named:** in the winner, bootstrap >= 0.6, null p <= 0.1, and not group-level by the site-confound guard.
  With about 34 stations the minimum detectable term is large; "nothing named" is an expected outcome and is
  reported as a result.

## Part 3: operations
Peak memory of each stage per run, from the SPARC Live logs where they say it, against cells x dates. Seattle's
failure is described, not graded.

## What triage hands to cycle 1
A ranked list of fixes, each with an off switch (off = bit-identical) and a sandbox case whose answer is written
before it runs, plus the DEV / TEST / SEALED proposal for sites. No fix is adopted here.

## A1, buckets adopted (6 Dec 2026, 9:58 AM ET)
Kyle chose "Adopt as proposed" on the decision card. Ground cycle 1 sets: **DEV** Pawnee (V2, V2-fix), Las Vegas BR1,
Houston BR1, Long Beach BR2, San Francisco BR3, and every CHI method-1 place. **TEST** Seattle BR4 (rerun from its
finished unwrapping with the cycle 1 candidate; one look), then one fresh site picked by A7.6. **SEALED** Phoenix east
valley, Salt Lake Valley, Hampton Roads: not downloaded or processed until a buyer or public claim.

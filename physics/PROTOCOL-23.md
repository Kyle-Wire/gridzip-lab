# Protocol 23: what carries the ~1 m low miss after the tool faults? (post hoc, spent data, a lead only)

*Written 2 Dec 2026, before this script was run. Seen before writing: CHI `FLOOD-WALLS-4-RESULTS.md` (E4, E5, E6).
With the two tool faults fixed (FloodSim PRs 34 and 36), the connected step with plain 0.06 banks misses by median
1.31 m (E4) and 1.04 m (E6), biased low (E6 −1.70 m). A quick split by gauged slope showed the low bias growing on
steep reaches (E6: −0.05 m below 0.5 m/km, −2.2 m above 4 m/km). Its answer is a lead for a sandbox case and a rule
tested on new pairs, never a verdict on these pairs.*

**Data.** r = the connected-step level with 0.06 banks minus the upper gauge's peak (NAVD88), from
`walls-4/e4-pairs.json` and `e6-pairs.json` (`M_banks006`). Pairs with |r| > 30 m are listed apart as gross faults.

**Research behind the terms.**
- Jarrett (1984), as cited in USGS WRI 85-4317: Manning's n in high-gradient streams (S > 0.002) rises with slope;
  Grant (1997, WRR 33(2)) notes Jarrett's finding that supercritical estimates in mountain streams come from
  underestimated roughness, and finds mean Froude ≈ 1.0 ± 0.2 above S ≈ 0.01. Our channel n is a fixed 0.035.
- USGS altitude-method codes (help.waterdata.usgs.gov `alt_meth_cd`): a gauge's altitude may be levelled (L), from
  GNSS, or "Interpolated from topographic map" (M). A map-read datum makes the measured level itself uncertain.

**Terms** (`FLOOD_REACH2`): `steep_roughness` ln max(1, S/0.002); `end_gap` S × metres from the last section to the
gauge; `bankfull_depth`; `ngvd29_gauge`; and, in step 2 only, `map_datum` and `datum_accuracy`.

**Steps.** Step 1 without datum fields. Step 2 adds `gauge-datum-quality.json` (fetched by THE-COW from NWIS
`siteOutput=expanded`) and drops pairs whose upper gauge has no stated accuracy. Both are reported.

**Guards.** Folds train E4 → test E6 and the reverse. Bootstrap B = 200 by upper gauge. Null: 19 shuffles. A term is
a lead if it is in the winner with inclusion ≥ 0.8, null p ≤ 0.05 and it transfers in both folds.

**What follows.** A physical lead (roughness, end gap) goes to a FloodSim edge sandbox case written before it runs. A
datum lead goes to a pre-registered gauge-quality rule for E8 (CHI plan amendment), since it is about the truth, not
the model. A null means the miss is not in these terms.

**Script:** `physics/flood_gap_p23.py <CHI checkout> [--datum docs/validation/walls-4/gauge-datum-quality.json]`.

## A1 (2 Dec 2026, after step 1 was read)

Step 1 (n 75): the winner is `ngvd29_gauge` alone, −4.7 m, inclusion 1.00, null p 0.05, transfers both ways. NGVD29
upper gauges miss by median −5.4 m (E4) and −4.7 m (E6); NAVD88 gauges by −1.1 m (E4) and −0.07 m (E6). The NCAT
shifts used were 0 to 1.3 m, so the conversion itself cannot make −5 m: the lead is the gauges' old datums, which
step 2 tests. Seen before writing this: the NAVD88-only slope split (E6 below 2 m/km median |r| 0.4 to 0.8 m; above
2 m/km biased −0.9 to −1.9 m). Step 1b, added here: the same search on NAVD88 upper gauges only (`--navd88-only`),
so the datum term cannot hide a physical one. Same guards.

## Results so far (2 Dec 2026)

- Step 1 (n 75; gross: E4 MI 04150800 +156 m, E4 AZ 09484580 −30 m, E6 NV 10310500 −33 m): `ngvd29_gauge` −4.7 m,
  inclusion 1.00, null p 0.05, transfers both ways. sd 1.75 → 1.38 m. A lead about the truth, not the model.
- Step 1b (NAVD88 only, n 62): null. No term pays beyond a level (robust −1.3 m); steep roughness, end gap and
  bankfull depth all stay out. The steep-reach low bias is real in the split but too noisy here to name a cause.
- Step 2 waits on `gauge-datum-quality.json` from THE-COW.
- Step 2 (n 75, with `gauge-datum-quality.json`, THE-COW commit 854fb09): winner `datum_accuracy` alone, −0.83 m
  per foot of USGS's stated altitude accuracy, inclusion 1.00, named with no look-alike within 10:1, null p 0.05,
  transfers both ways; sd 1.75 → 1.25 m, 0.36 bit per reading. By altitude method: map-read (M, n 10) median −5.4 m,
  DEM-read (N, n 4) −5.1 m, levelled (L, n 13) −0.1 m. All 16 gauges with stated accuracy worse than 1 ft miss by
  more than 0.6 m (median −5.4 m). A likely reading, not tested here: for map-read sites `alt_va` is the land at the
  gauge, not the gauge's zero, so the bank height is counted twice.
- On gauges with stated accuracy ≤ 1 ft, the connected step (E6, the current rule) has median |r| 0.67 m, bias
  +0.08 m, 52 % over 0.60 m (n 29). The low bias was the gauges; the scatter is the model's open problem.

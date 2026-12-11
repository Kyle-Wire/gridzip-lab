# Findings 36: the sea-level misses follow nothing the library can name

*10 Dec 2026.* Protocol 36. Output: `results/physics/sealevel_compressor.json`. Chart: `physics/figures/p36_sealevel.png`.

| case | readings | winner | bits saved / reading | null p (19 shuffles) | leave-one-gauge-out |
|---|---|---|---|---|---|
| range | 729 gauge-years | estuary_depth_gain, +0.19 m of range per m of sea rise (Philadelphia only) | 0.025 | 0.9 | does not transfer |
| days | 189 gauge-years | none (level −0.13) | 0 | 1.0 | n/a |
| planted check | same | nodal_cycle (0.023 found, 0.020 planted) and range_growth (13 found, 15 planted) | 0.68, 0.15 | 0.05, 0.05 | tool works |

What it says:
- **Nothing is named.** The tide's height above the mean sea scatters by 0.014 m (0.5 in) a year across 729
  gauge-years, and no term beats shuffled data. FloodSim's assumption that high water rises with the mean holds at these
  gauges to within that scatter.
- **One lead, not proven:** at Philadelphia the range grew about 0.19 m per metre of rise over 1990-2025. It fails the
  null, rests on 36 years at one gauge, and time and sea level can't be told apart there (the Delaware channel was
  deepened in the same years). If it were real and carried on, Philadelphia's 2100 Intermediate high water (+1.21 m)
  would be about 0.2 m higher than FloodSim holds. It is worth a note in the report's limits, not a model change.
- **Flood days:** lifted to each year's own sea level, the old tides predict the measured count with no bias the
  library can name (mean log ratio −0.13, i.e. about 12 % high). The fast loop's window-mean prediction read low
  (about three-quarters of measured) because flood days grow faster than linearly with level, so a window's mean level
  under-counts its high years. That is arithmetic, not a missing process.
- The fast loop's one failed check (S1, today's level set 0.03 m high at the median and 0.08 m on the Gulf) is not a
  physics miss: NOAA's Intermediate curve simply sits above the sea measured in 2021-2025. The compressor has nothing
  to add there; the fix is to start "today" from the measurement.

Limits: 10 gauges; one estuary gauge; no river-flow or wind term had data here (USGS flow is not fetched); gauge-years
within a gauge are not independent, which the within-gauge shuffle only partly respects.

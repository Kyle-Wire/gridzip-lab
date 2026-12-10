# Protocol 37: the compressor across every model, and upgrades to the compressor

*10 Dec 2026, written before any upgrade was scored and before the sweep read a residual.* Kyle asked for the
compressor to run on every current model's errors, with pictures of the data points and of what may be missing, every
signal shown (weak ones too), and for ways to improve the compressor itself.

## Part A: the sweep (report only; every table is spent DEV data)

One table per model: one row per reading, `y` = model minus measured (or the model's own error measure), a group label
(site, station, fire, storm, direction), the inputs the model threads already built, and where and when when known.
No TEST or SEALED reading is opened: fire uses the DEV fires only (A42 untouched), hurricane uses Atlantic 1979-2025
only (2026 and East Pacific untouched), heat uses the 13 spent networks (TEST-H1/H2 untouched), ground uses the spent
sites, flood uses the DEV gauges, the Sandy marks baseline, the tidal triage sensors and the sea-level DEV gauges.
Nothing here is a model result or a claim; each named signal is a lead for that model's fast loop (rule 10).

Per table the same passes run, so the models can be read side by side:
1. **Signal table.** Every input against the error: rank correlation, a two-level null (between groups by shuffling
   group means; within groups by shuffling inside each group), false-discovery q over the whole table, and the
   family-wise p from the largest statistic. Weak signals stay on the chart, greyed, with their p.
2. **Formula search.** The existing engine (`physlib.guards.analyse`): library terms where a thread already wrote
   them, plain input terms otherwise; winner, bits saved per reading, null p, bootstrap share, left-group-out transfer.
3. **Where the error clusters.** Share of error variance that is a per-group offset; neighbour (space) and
   lag (time) structure left in the residual after the winner.
4. **Upgrades from part B that passed**, applied to the same table.

## Part B: compressor upgrades. Each is tested on planted data first; pass rule fixed here

Planted tests use synthetic tables shaped like the real ones (clustered groups, 20 to 5,000 rows). 40 seeds each
unless stated. An upgrade is KEPT only if it passes both of its lines; otherwise it is reported as dropped.

| id | upgrade | keeps if (power) | and (false finds) |
|---|---|---|---|
| U1 | Two-level null: between-group and within-group shuffles instead of one row shuffle | finds a planted group-level term in at least 80 % of seeds at the strength where the row shuffle finds it | on clustered noise (group offsets = 50 % of variance, group-level inputs) flags at 5 % in no more than 10 % of seeds, where the row shuffle is expected to exceed 30 % |
| U2 | Largest-statistic family p and false-discovery q over the signal table | planted single input found at family p below 0.05 in at least 80 % of seeds | 20 noise inputs: any family p below 0.05 in no more than 10 % of seeds |
| U3 | Interaction terms: products and gates of the top inputs, scored by left-group-out gain with a largest-gain null | planted product and planted gate each named in at least 70 % of seeds | noise and main-effects-only tables: an interaction reported in no more than 10 % of seeds |
| U4 | Leftover structure: neighbour (Moran) and lag tests on the residual with permutation p, plus the group-offset share | planted smooth spatial field and planted AR(1) each flagged in at least 80 % of seeds | independent noise flagged in no more than 10 % of seeds |
| U5 | Small symbolic regression: depth-2 expressions over the inputs (ratio, product, power, log, step), cost by description length, largest-gain null, left-group-out check | planted ratio law, power law and step each recovered (right inputs and form family) in at least 70 % of seeds | noise: any expression reported in no more than 10 % of seeds |
| U6 | Model-free ceiling: boosted trees scored left-group-out against the named formula, to size what the library cannot say | planted non-library shape (a sine of an input): ceiling beats the formula by at least 5 % of variance in at least 80 % of seeds | noise: ceiling above 5 % of variance in no more than 10 % of seeds |
| U7 | Cross-model shared terms: the same role (level, contrast slope against the model's own prediction, group-offset share) measured in every table and pooled with a signed combination | a contrast law planted weakly in three tables (each alone under 50 % power) found pooled in at least 80 % of seeds | no planted law: pooled p below 0.05 in no more than 10 % of seeds |

A dropped upgrade is still listed in the findings with its numbers. Upgrades run only after the engine's own tests
(`python -m physlib.test_physlib`) pass on this branch, and those tests must still pass at the end.

## Outputs

`physlib/scan.py` (upgrades), `physlib/test_scan.py` (planted tests, the table above), `physics/sweep37/` (tables,
run, figures), `results/physics/sweep37/*.json`, `physics/FINDINGS-37.md`, charts in `physics/figures/p37_*.png`.

## Amendment A1 (10 Dec 2026, before any planted test ran)

- U1b, an extra line for serially correlated rows (hourly sensors): the within-group null may rotate each group's
  rows in time order instead of shuffling them. Keeps if, on AR(1) rows (rho 0.8) with an AR(1) input and nothing
  planted, the rotation flags at 5 % in no more than 10 % of seeds where the shuffle exceeds 30 %; and a planted
  within-group term found by the shuffle in at least 80 % of seeds is found by the rotation in at least 60 %.
- False-find lines use 200 seeds (a 10 % line read on 40 seeds is too coarse); power lines keep 40.
- Planted tests use 199 shuffles per test for speed; the real sweep uses 999 (499 for interactions and symbolic).

## Amendment A2 (10 Dec 2026, after the planted tests of U1 to U7 were read)

- U1 failed its power line as written (found in 15 % of seeds at the strength where the row shuffle "finds" 80 %).
  That line was badly posed: the row shuffle flags clustered noise in 56 % of seeds, so its 80 % is not power. Post
  hoc and labelled as such: against a valid test of the same question (t test on the 12 group means) the two-level
  null keeps 0.76 to 0.94 of the power at every strength tried (0.69 vs 0.81 at b 0.8). U1 stays DROPPED under the
  written rule; it is used in the sweep anyway because the alternative is known to be wrong on clustered tables, and
  the sweep shows the old row p beside it.
- U7 failed by one seed (pooled 31 of 40, line 32). Dropped: no pooled p is reported. The per-table roles are
  still listed, as description.
- U1c, new, rule fixed here before it runs: the engine's own null search (`guards.null_search`) gets a `clusters`
  option that draws the same clustered surrogates. Keeps if, on clustered noise (12 groups x 20 rows, half the
  variance in group offsets, six group-level library terms), the engine's null p falls under 0.05 in no more than
  10 % of 100 seeds where the row shuffle exceeds 30 %; and a planted group-level term at b = 1.0 keeps a null p
  under 0.05 in at least 70 % of 40 seeds.

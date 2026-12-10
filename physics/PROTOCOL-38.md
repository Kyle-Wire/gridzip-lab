# Protocol 38: compound flooding terms (10 Dec 2026)

Owner: thread "Build and test compound flooding". Terms: `physlib/compound_terms.py` (`FLOOD_COMPOUND`, 11 terms).

**Why.** FloodSim's one-system sandbox (FloodSim `benchmarks/compound/`) shows drains that ignore a river at their
outfall and backflow water created from nothing; the first tidal probe found coastal boxes with no outfall that feels
the tide. Before any long compound run, the compressor needs terms that can tell these apart in real misses.

**Step 1 (this commit), planted test.** `python -m physics.compound38`. 240 made-up readings in 12 sites.
Pass rule, written before running: each planted term is the first winner in at least 4 of 5 seeds, and with nothing
planted no physics term is named in at least 4 of 5 seeds.

**Step 2 (not run).** The compound fast loop's misses (FloodSim `benchmarks/compound/FASTLOOP.md`), at the setting
`physlib/bo_loop` finds best, with the null test. Not before there are at least 20 scored site-storms: the 10 Dec tidal
(6 runs) and street-ponding (9 runs, 3 sensors) probes are too few to name anything.

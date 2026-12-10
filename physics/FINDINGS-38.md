# Findings 38: compound flooding terms, planted test (10 Dec 2026)

`python -m physics.compound38` (85 s, CPU): **PASS, 12 of 12.** Each of the 11 terms in `FLOOD_COMPOUND` was the first
winner in 5 of 5 seeds when planted at 1 sd; with nothing planted the compressor named no term in 5 of 5 seeds.
Result file: `results/physics/compound38.json`.

What this shows: the terms are distinguishable from each other and from site offsets at n = 240 in 12 sites.
What it does not show: anything about FloodSim. No real miss has been read. The pass rule is Protocol 31's, and the
protocol file and this run went in one commit (the rule was not changed after the result).

Step 2 waits for at least 20 scored site-storms from the compound fast loop.

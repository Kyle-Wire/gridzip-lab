# Findings 25: audit terms, step 1 (planted-law test)

Run 5 Dec 2026, `python -m physics.audit25` (results/physics/audit25.json). **PASS: 18 of 18.**
Every one of the 16 planted terms was the first (and only) winner in 5 of 5 seeds; with nothing planted, no term
was named in any seed of any domain (15 of 15). Harness note: the coding range was widened from +-4 to +-8 after the
first attempt stopped on two readings outside the range (no result had been produced).

What this shows: each term is distinct enough from the others and from plain group offsets to be named at 1 sd.
What it does not show: that any of them is present in real errors. That is step 2, under each model's protocol.

The audit's sandbox findings that these terms target (model-audit/MODEL-AUDIT-2026-12-05.md):
- wind `force_moment`: WindSim's regularised collision applies body forces at (1.5 - 1/(2 tau)) of strength,
  0.50 at tau0 0.50005 (measured on WindSim's own step: 0.500 / 0.667 / 1.000 at tau 0.50005 / 0.6 / 1).
- flood `bridge_afflux`, `deck_contact`: a face loss passes the bridge afflux sandbox (0.94x, 0.88x); extra n fails
  the deck case.
- fire `cure_deficit`, `irrigated_evt`: a green-fuel map cuts sandbox grass over-burn 17.5 -> 0.6 km2.

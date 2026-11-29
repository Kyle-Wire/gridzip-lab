# Findings 17: the along-wind street error is a contrast error (protocol 17; 29 Nov 2026)

`python physics/street_fields.py` (a few minutes on CPU) and `python physics/figures17.py`. Data: WindSim F3 step 6 R0
(Case C 1D, D/16) and step 10 (Tominaga and Shirzadi 2021, 1H and 3H). The figure is
`physics/figures/street/street_contrast.png`.

**Synthetic checks pass.** S1 and S2 are each silent in 10 of 10 seeds.

**S1, Case C + the held-out copy (167 points): `fetch_b` is named; the street words are not.**
- **Winner.** ln(model/measured) = 0.077 + 0.39 · ln(model / its median) − 0.14 · [T21] · e^(−(x + 2.5)/2.5).
  It transfers both ways between the datasets, C → T1 and T1 → C, and both ways upstream and downstream, at null
  p 0.05.
- **`contrast` (0.39) carries the street pattern.** It is a T.WIND term, so it is outside the rule's geometry list, but
  the guards name it with no look-alike within 10:1. The model's fast places are too fast and its slow places too slow.
  Roughly, measured ∝ model^0.61, so the LBM's speed contrasts are about 1.6× too strong in log terms.
- **The geometry words get no weight** once contrast is in: `along`, `cross` and `inter` all have inclusion 0 (`inter`
  bootstrap 17 %). The "along-wind street too fast, cross streets too slow" seen on the map is this one contrast, not
  a street-specific error.
- **`fetch_b` pays** (inclusion 1.0, bootstrap 93 %, all folds), but only in its T21 shape: an entrance term that
  decays over about 2.5 block widths, offsetting the T21 dataset near the array front. Its form is not pinned (e^(−x/1.7),
  1/x and e^(−x/3.3) are within 3 bits). It can be read as the 2D mean vector against the scalar speed near the front
  row, where the flow turns most, rather than as model physics.

**S2, held-out with the tower (3H, 104 points): not named.** The winner is `contrast_along` (contrast inside the
along-wind street) at null p 0.05, with `along` at inclusion 0.73 and bootstrap 30 %. It is the same word, localised,
but it does not pay under the rule.

**Reading.**
- The LBM's street error on this layout is mainly a **contrast** error, and it is the same on AIJ's data and on
  independent data. This is the word the first compressor run found on Case C (FINDINGS.md, 22 Nov), there said to fade
  with resolution. Step 10 shows it does not fade at 16 cells per block.
- A contrast error that is too strong means **too little mixing**: momentum is not exchanged enough between fast and
  slow air (street and wake, street and the flow above the roofs). Candidates for WindSim, each under its own protocol
  and never as a correction factor:
  - the sub-grid eddy viscosity (Cs is 0.12; earlier Cs tests only looked at the level);
  - the resolved turbulence that enters the array (inflow length scale and intensity at roof height);
  - the averaging (the sharpest points are also the least converged, with p95 change 0.14 to 0.31).
- Only as an in-sample illustration: dividing out model^0.39 and the level puts 97 % of C's points and 73 % of the
  held-out ones within ±25 %, against 75 % and 38 % with the level removed alone. This is not a correction WindSim
  uses, and it proves nothing out of sample.

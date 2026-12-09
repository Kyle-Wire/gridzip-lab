# Protocol 31: pluvial (street ponding) terms

*9 Dec 2026.* Why: the flood coverage audit found that every buyer report runs rain on the block and that the one
street-depth test (Forest Hills under Ida) failed for reasons the river terms do not cover: drain capacity and rain.
Project rule 8 asks for the compressor's domain terms before hand tuning.

**Terms:** `physlib/pluvial_terms.py`, `FLOOD_PLUVIAL`, 11 terms (drain over-capacity, rain ratio, basin fill, combined
sewer, sewer era, grate bypass, cell closure, outfall tailwater, antecedent wetness, leaf clog, inlet density).
Residual r = measured minus model depth (m) at a street sensor or mark.

**Step 1 (this commit), synthetic only:** `python -m physics.pluvial31`. Pass rule, written in the script before it
ran: each planted term is the first winner in at least 4 of 5 seeds, and with nothing planted no physics term is
named in at least 4 of 5 seeds. One change after a first crash and before any result: the code-length grid was widened
from ±8 to ±30 because the area-ratio terms are heavy-tailed and one reading fell outside it.

**Result:** PASS, 12 of 12 rows at 5 of 5 (`results/physics/pluvial31.json`).

**Step 2 (not run):** the misses of FloodSim's pluvial fast loop at the FloodNet DEV sites
(FloodSim `benchmarks/pluvial/FASTLOOP.md`), once those runs exist. Inputs per site-storm: peak intensity, the city's
design intensity, the model's sizing intensity, gauge and model rain, contributing and ponded area, spill height,
combined-sewer flag, median year built, approach slope. Groups = sites; folds leave one site out.

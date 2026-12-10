"""PROTOCOL-FIRE A58: AG1 green-farmland terms against M5's over-burned cells (exploration, no model change).

python physics/fire_ag1.py <runs>/ag1_cells --out results/ag1/cells.json
physics/fire_a45.py's search, over side only, with physlib.terms.AG1_CELL in place of SPREAD_A45 (fire constants, held-out
bits per fire, block bootstrap, within-fire permutation null). Planted check on ag_green; noise twin as A45. Lead rule as
A45: lowers held-out bits on >= 5 of 7 fires and keeps its sign on >= 5 of 7, both checks passing.
"""
import sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "physics"))
from physlib import terms as T  # noqa: E402

if __name__ == "__main__":
    import fire_a45 as M
    T.SPREAD_A45 = T.AG1_CELL; M.PLANT.update(over="ag_green")
    if "--side" not in sys.argv: sys.argv += ["--side", "over"]
    M.main()

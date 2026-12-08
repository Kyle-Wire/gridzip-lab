"""PROTOCOL-FIRE A52 section 3 rehearsal, last step: A45's cell search and A46's house search on the three rehearsal
fires (Marshall, East Troublesome, Almeda), M5 against M6 (exploration; does M6 shrink the miss list?).

python physics/fire_a52_reh.py --cells  <runs>/a45_tables|<runs>/a52_cells_m6 --out <json> [--side over|miss]
python physics/fire_a52_reh.py --houses <runs>/a52_houses --out <json> --offset=off_m5|off_m6 --thin=auto
Same libraries, planted checks, null and noise twin as A45 (SPREAD_A45) and A46 (URBAN_A46, null = readings shuffled
within fire). With three fires the A45/A46 lead rule (5 of 7) cannot be met; a term is reported as "steady" if it
lowers held-out bits and keeps its sign on 3 of 3. What is compared is bits saved per reading and the named terms,
M5 against M6, on the same rows (cells: each model's own over/miss rows, so the row sets differ; houses: same rows).
"""
import sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "physics"))

REH = ["marshall_2021", "east_troublesome_2020", "almeda_2020"]

if __name__ == "__main__":
    if "--cells" in sys.argv:
        import fire_a45 as M
        M.ORDER = REH
        if hasattr(M, "RULE"): M.RULE = (3, 3)
        sys.argv.remove("--cells"); M.main()
    else:
        import fire_a46 as M
        M.ALL = REH; M.RULE["all"] = (3, 3)
        sys.argv.remove("--houses"); sys.argv.append("--null=readings"); sys.argv.append("--lib=all"); M.main()

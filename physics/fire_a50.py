"""PROTOCOL-FIRE A50: batch screen of missing fire variables (exploration, no model change).

python physics/fire_a50.py --cells  <runs>/a50_cells  --out results/a50/cells.json   [--side over|miss]
python physics/fire_a50.py --houses <runs>/a50_houses --out results/a50/houses.json --offset=off_m5|off_u1b --thin=auto
As physics/fire_a48.py: A45's search with SCREEN_A50_CELL (planted gust_factor over, aspect_sw miss) and A46's with
SCREEN_A50_HOUSE (planted veg15, null = readings shuffled within fire, results under "all:<offset>"). Terms whose
readings a table lacks (burned_10y, treated_10y without the history files; sun_inc on the miss side) are skipped.
"""
import sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "physics"))
from physlib import terms as T  # noqa: E402

if __name__ == "__main__":
    if "--cells" in sys.argv:
        import fire_a45 as M
        T.SPREAD_A45 = T.SCREEN_A50_CELL; M.PLANT.update(over="gust_factor", miss="aspect_sw")
        sys.argv.remove("--cells"); M.main()
    else:
        import fire_a46 as M
        M.LIB["all"] = T.SCREEN_A50_HOUSE; M.PLANT["all"] = "veg15"
        sys.argv.remove("--houses"); sys.argv.append("--null=readings"); sys.argv.append("--lib=all"); M.main()

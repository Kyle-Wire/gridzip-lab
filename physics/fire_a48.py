"""PROTOCOL-FIRE A48: pre-fire greenness readings against M5's errors (exploration, no model change).

python physics/fire_a48.py --cells  <runs>/a48_cells  --out results/a48/cells.json   [--side over|miss]
python physics/fire_a48.py --houses <runs>/a48_houses --out results/a48/houses.json --offset=off_m5|off_u1b --thin=auto
Cells: physics/fire_a45.py's search with physlib.terms.GREEN_A48_CELL in place of SPREAD_A45; planted curing (over side),
ndmi_anom (miss side). A45's null permutes y within fire; with no offset that has the same law as shuffling the
readings within fire (y independent of the readings either way), so A48's "readings" null is met as written.
Houses: physics/fire_a46.py's search with GREEN_A48_HOUSE as the all-fire library, planted ring_ndmi_anom, null =
readings shuffled within fire, lead rule 5 of 7 and 5 of 7 (results stored under the key "all:<offset>").
"""
import sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "physics"))
from physlib import terms as T  # noqa: E402

if __name__ == "__main__":
    if "--cells" in sys.argv:
        import fire_a45 as M
        T.SPREAD_A45 = T.GREEN_A48_CELL; M.PLANT.update(over="curing", miss="ndmi_anom")
        sys.argv.remove("--cells"); M.main()
    else:
        import fire_a46 as M
        M.LIB["all"] = T.GREEN_A48_HOUSE; M.PLANT["all"] = "ring_ndmi_anom"
        sys.argv.remove("--houses"); sys.argv.append("--null=readings"); sys.argv.append("--lib=all"); M.main()

"""PROTOCOL-FIRE A54 read 3b: A46's house search on the M5 offset with the TCC yard-tree readings (exploration).

python physics/fire_a54.py <runs>/a54_houses --out <json> --set=tcc|tcc_cc --thin=auto
tcc: TCC_A54_HOUSE (tcc15, tcc30, tcc100, tcc_none); tcc_cc: the same plus A50's cc15. Run as A46's "all" library on
all seven fires (as physics/fire_a50.py), planted check on tcc15 (0.8 per sd, the fire with the largest sum p(1-p)),
noise twin, null = readings shuffled within fire, lead rule 5 of 7 / 5 of 7. Results under "all:off_m5" in each file.
"""
import sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT / "physics"))
from physlib import terms as T  # noqa: E402

if __name__ == "__main__":
    import fire_a46 as M
    s = next((a.split("=", 1)[1] for a in sys.argv if a.startswith("--set=")), "tcc")
    sys.argv = [a for a in sys.argv if not a.startswith("--set=")]
    M.LIB["all"] = T.TCC_A54_HOUSE if s == "tcc" else T.TCC_CC_A54_HOUSE; M.PLANT["all"] = "tcc15"
    sys.argv += ["--null=readings", "--lib=all", "--offset=off_m5"]; M.main()

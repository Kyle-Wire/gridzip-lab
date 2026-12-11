"""Self-test for the rollout terms: python -m physlib.test_rollout_terms (from the repo root, ~1 min).
Checks only what Protocol 45G showed the terms can do: silence on noise, and the steady / levelling-off laws."""
import sys, warnings
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "physics" / "rollout45"))
warnings.filterwarnings("ignore")


def test_laws():
    sys.argv = ["s2_terms.py", "import-only"]
    import s2_terms as S
    for law in ("none", "drift", "saturate"):
        got = [S.name_law(*S.table(np.random.default_rng(100 + s), law)[:2], S.table(np.random.default_rng(100 + s), law)[2], 0.01)["law"] for s in range(3)]
        assert got.count(law) >= 2, (law, got)


if __name__ == "__main__":
    test_laws(); print("rollout terms ok")

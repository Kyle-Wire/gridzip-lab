"""Self-tests for the BO -> compressor loop: python -m physlib.test_bo_loop (from the repo root).
Pass rules (written before running): (1) planted case: BO's best scale knob lands within 10 % of the value that
minimises the score, and the compressor names a grade term (grade or manning_slope) on the residual at BO's best;
(2) null case (no slope effect planted): BO still lands within 10 %, and the compressor names nothing."""
import warnings
import numpy as np
from physlib import bo_loop as B, engine as E, terms as T
warnings.filterwarnings("ignore")


def _site_set(seed, slope_effect):
    rng = np.random.default_rng(seed); n = 160
    Q = np.exp(rng.uniform(np.log(5), np.log(400), n)); SL = rng.uniform(0.001, 0.03, n)
    h = 0.3 * Q ** 0.4 * rng.lognormal(0, 0.05, n)
    meas = 1.7 * Q ** 0.4 * np.exp(slope_effect * SL) * rng.lognormal(0, 0.05, n)
    ctx = {"Q": Q, "SL": SL, "h": h}
    def evaluate(x):
        sim = x[0] * Q ** 0.4; r = np.log(meas / sim)
        return {"score": float(np.median(np.abs(r))), "residual": r, "ctx": ctx}
    grid = np.linspace(0.5, 4.0, 4001); sc = [evaluate([c])["score"] for c in grid]
    odd = np.arange(n)[1::2]; even = np.arange(n)[0::2]
    return evaluate, float(grid[int(np.argmin(sc))]), [("odd -> even", odd, even), ("even -> odd", even, odd)]


def _run(slope_effect):
    ev, c_true, folds = _site_set(3, slope_effect)
    out = B.tune_then_compress(ev, [[0.5, 4.0]], T.flood_terms, E.Grid(0.005, -3.0, 3.0), budget=8, folds=folds,
                               log=[True], name=f"bo-loop slope {slope_effect}")
    return out, c_true


def test_planted_named():
    out, c_true = _run(-20.0)
    assert abs(out["best_x"][0] / c_true - 1) < 0.10, (out["best_x"], c_true)
    assert set(out["named"]) & {"grade", "manning_slope"}, out["named"]
    assert out["verdict"].startswith("MISSING PHYSICS"), out["verdict"]


def test_null_silent():
    out, c_true = _run(0.0)
    assert abs(out["best_x"][0] / c_true - 1) < 0.10, (out["best_x"], c_true)
    assert out["named"] == [], out["named"]


def test_suggest_spread_start():
    rng = np.random.default_rng(0)
    assert np.allclose(B.suggest([], [], 2, rng), [0.5, 0.5])
    assert np.allclose(B.suggest([[0.5, 0.5]], [1.0], 2, rng), [0.2, 0.8])


if __name__ == "__main__":
    for f in (test_suggest_spread_start, test_planted_named, test_null_silent):
        f(); print("ok", f.__name__)

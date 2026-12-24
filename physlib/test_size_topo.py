"""Quick planted checks for physlib.size and physlib.topo (the full 200-seed runs are physics/sweep56/planted_*.py)."""
import numpy as np
from physlib import size as Z, topo as T


def _table(seed, k=1.0, G=20, m=10):
    rng = np.random.default_rng(seed); g = np.repeat(np.arange(G), m); x = rng.normal(size=G * m); w = rng.normal(size=G * m)
    obs = x + 0.5 * w + 0.4 * rng.normal(size=G * m); pred = k * x + 0.5 * w + 0.2 * rng.normal(size=G * m)
    return obs, pred, {"x": x, "w": w}, g


def test_response_ratio_finds_a_doubled_response():
    o, p, X, g = _table(1, k=2.0); r = Z.response_ratio(o, p, X, g, hold="all", n_boot=300)["inputs"]
    assert r["x"]["verdict"] == "too strong" and 1.6 < r["x"]["ratio"] < 2.4
    assert 0.6 < r["w"]["ratio"] < 1.6          # coverage of the right inputs is scored over 200 seeds in planted_size.py


def test_response_ratio_null_holds_one():
    o, p, X, g = _table(2, k=1.0); r = Z.response_ratio(o, p, X, g, hold="all", n_boot=300)["inputs"]
    assert all(v["lo"] <= 1 <= v["hi"] for v in r.values())


def test_size_split_scale():
    o, p, X, g = _table(3, k=1.0); s = Z.size_split(o, 0.5 * p, g, n_boot=300)
    assert 1.6 < s["scale"] < 2.4 and s["size_share"] > 0.3


def test_collinear_shares_warn():
    o, p, X, g = _table(4); X = {"a": X["x"], "b": -X["x"] + 1e-3 * X["w"]}
    assert Z.response_ratio(o, p, X, g, hold="all", n_boot=50)["warning"]


def test_local_scan_and_blobs_find_two_patches():
    rng = np.random.default_rng(5); xy = rng.uniform(0, 1, (240, 2)); g = np.repeat(np.arange(4), 60); e = rng.normal(size=240)
    for cx, a in ((0.25, 2.0), (0.75, -2.0)):
        i = np.flatnonzero(g == 0); d = np.hypot(xy[i, 0] - cx, xy[i, 1] - 0.5); e[i[np.argsort(d)[:12]]] += a
    assert T.local_scan(e, xy, g, n_perm=99)["fam_p"] <= 0.05
    assert T.blobs(e, xy, g, n_perm=99)["fam_p"] <= 0.05


def test_persistence_pairs():
    nb = [np.array([1]), np.array([0, 2]), np.array([1, 3]), np.array([2])]
    pr = T.persistence(np.array([3.0, 1.0, 2.0, 0.0]), nb)
    fin = [(b, d) for b, d, _ in pr if np.isfinite(d)]
    assert fin == [(2.0, 1.0)]


def test_after_test_runs_shape_gate_on_raw_levels(tmp_path):
    import pandas as pd
    from physlib import residuals as R, after_test as A
    rng = np.random.default_rng(7); g = np.repeat(np.arange(8), 15); x = rng.normal(size=120)
    obs = 20 + 3 * g + x + 0.3 * rng.normal(size=120); pred = 20.5 + 3 * g + 0.4 * x + 0.1 * rng.normal(size=120)   # levels, too weak response
    d = pd.DataFrame(dict(g=g, obs=obs, pred=pred, e=pred - obs, x=x)); p = tmp_path / "t.csv"
    R.write(d, dict(engine="test", commit="0", bucket="SANDBOX", y="e", y_def="model minus measured", unit="m", obs="obs", pred="pred",
                    groups="g", inputs={"x": {"uses_obs": False}}), p)
    r = A.run(p, n_perm=99)
    assert "gate/shape miss" in r and r["response_ratio"]["x"]["verdict"] == "too weak"

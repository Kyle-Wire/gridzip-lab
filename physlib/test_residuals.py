"""Planted checks for the residual-table reader, the lead gate and the input-uncertainty step.
python -m pytest -q physlib/test_residuals.py"""
import json
import numpy as np, pandas as pd, pytest
from physlib import inputmc as M, residuals as R


def _table(tmp, seed=0, effect=0.9, bucket="DEV", n_groups=24, per=30):
    rng = np.random.default_rng(seed); g = np.repeat(np.arange(n_groups), per); n = len(g); a = rng.normal(size=n) + rng.normal(size=n_groups)[g]; b = rng.normal(size=n); obs = rng.normal(5, 1, n)
    y = effect * a + rng.normal(0, 1, n) + rng.normal(0, 0.5, n_groups)[g]; pred = obs + y; leak = y + rng.normal(0, 0.1, n)                 # leak is built from the measurement
    df = pd.DataFrame(dict(event=[f"e{i}" for i in g], obs=obs, pred=pred, err=y, slope=a, cover=b, miss_class=leak))
    meta = dict(engine="sandbox", commit="planted", run="t", bucket=bucket, y="err", y_def="model minus observed", unit="m", obs="obs", pred="pred", groups="event",
                inputs=dict(slope=dict(unit="-", meaning="planted cause", uses_obs=False), cover=dict(unit="-", meaning="noise", uses_obs=False), miss_class=dict(unit="m", meaning="built from the miss", uses_obs=True)))
    return R.write(df, meta, tmp / "t.csv")


def test_gate_finds_planted_and_refuses_leak(tmp_path):
    t = R.load(_table(tmp_path)); g = R.gate(t, n_perm=299)
    assert g["leads"] == ["slope"]; assert g["inputs"]["cover"]["status"] == "not found"; assert g["inputs"]["miss_class"]["status"].startswith("built from the measurement"); assert g["planted_power"] >= 0.6


def test_gate_is_quiet_on_noise(tmp_path):
    hits = sum(bool(R.gate(R.load(_table(tmp_path, seed=s, effect=0.0)), n_perm=199, planted=False)["leads"]) for s in range(12)); assert hits <= 2


def test_held_out_refused_and_bad_meta_caught(tmp_path):
    p = _table(tmp_path, bucket="SEALED")
    with pytest.raises(PermissionError): R.load(p)
    assert R.load(p, allow_held_out=True).n == 720
    m = json.loads(R.meta_path(p).read_text()); m["inputs"]["ghost"] = dict(uses_obs=False); del m["groups"]; R.meta_path(p).write_text(json.dumps(m)); bad = R.check(p)
    assert any("groups" in b for b in bad) and any("ghost" in b for b in bad)


def test_input_budget_tells_input_error_from_missing_physics():
    rng = np.random.default_rng(3); n = 60; base = dict(dem=rng.normal(10, 2, n), cover=rng.uniform(0.2, 0.8, n), rough=rng.uniform(0.02, 0.06, n)); spreads = dict(dem=0.15, cover=("rel", 0.2), rough=("rel", 0.3))
    model = lambda d: 2.0 - 0.8 * (d["dem"] - 10) + 1.5 * d["cover"] + 10 * d["rough"]
    truth = dict(dem=base["dem"] + rng.normal(0, 0.15, n), cover=base["cover"] * (1 + rng.normal(0, 0.2, n)), rough=base["rough"] * (1 + rng.normal(0, 0.3, n)))
    a = M.input_budget(model, base, spreads, obs=model(truth), n=96, seed=1); assert a["verdict"] == "inputs first" and a["share"] > 0.7 and a["inside_2sd"] > 0.85
    b = M.input_budget(model, base, spreads, obs=model(truth) + 0.9 * np.sin(base["dem"]) + 0.6, n=96, seed=1); assert b["verdict"] == "structure remains" and b["share"] < 0.4
    assert max(a["by_input"], key=a["by_input"].get) in ("dem", "cover")

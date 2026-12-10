# BO step in the compressor workflow (10 Dec 2026)

Kyle (9 Dec): Bayesian optimization (BO) results must feed the compressor so we uncover the missing pieces.
Helper: `physlib/bo_loop.py` (numpy only). Tests: `python -m physlib.test_bo_loop` (~4 s).

## The loop
1. **BO tunes the knobs a model already has** (1-3 at a time) on the fast-loop DEV score. 8 runs is the default
   budget; in the FloodSim sandbox 8 BO runs matched a 16-run grid (FloodSim PR 56, `benchmarks/cycles/bo/`).
2. **The compressor reads the residual at BO's best setting** (`engine.run_case` with the domain's terms).
   Tuning first matters: a residual taken at a badly set knob is mostly that knob, and the compressor will name it.
3. **A named term that transfers across folds is missing physics.** Build it as a new switch with an off setting
   (off = bit-identical), add its strength to the knob list, and BO tunes it next turn with the old knobs.
4. **Nothing named means stop adding switches**: the knobs explain what the data can show.

Two warning signs the helper reports: the score plateaus while the compressor still names a term, and a knob whose
best value sits on its bound (`on_bound`), which usually means the knob is soaking up something else.

## Calling it
In-process (sandbox, CPU rescoring), where one evaluation is cheap:
```python
from physlib import bo_loop as B, engine as E, terms as T
def evaluate(x):            # x = knob values; return the score, per-reading residual and the context the terms need
    ...
    return {"score": median_abs_err, "residual": np.log(meas / sim), "ctx": {"Q": Q, "SL": SL, "h": h}}
out = B.tune_then_compress(evaluate, bounds=[[0.02, 0.06]], terms=T.flood_terms, grid=E.Grid(0.005, -3.0, 3.0),
                           budget=8, folds=folds, name="G3 channel n")
out["best_x"], out["named"], out["verdict"], out["bits_saved_per_reading"]
```
Across real runs (GPU jobs, hours each), one setting at a time from a `tried.json`:
```
python -m physlib.bo_loop suggest tried.json
  {"bounds": [[0.02, 0.06]], "log": [false], "tried": [{"x": [0.035], "score": 0.47}, ...]}
  -> {"next": [...], "tried": 3, "best_so_far": [...]}
```
When the budget is spent, pass the best run's residuals to `B.compress_at_best(residual, ctx, terms, grid, folds)`.

Terms per domain: flood `terms.flood_terms(ctx)` (or `pluvial_terms.FLOOD_PLUVIAL`), wind `terms.WIND`, heat
`terms.HEAT` / `HEAT_C2`, fire and the rest as in `terms.DOMAINS`. Use the same folds as the domain's case in `cases.py`.

## Rules
- Tune on DEV only. BO's best is fitted there, so its DEV score is optimistic; TEST and SEALED are read only after the
  candidate is pinned.
- Write the one-line pass rule before scoring, as for any fast-loop variant.
- Log each turn (knobs, budget, best, named term, verdict) in the test ledger with the variant.

## Self-test (pass rules written before running)
Made-up flood set, 160 sites, depth ∝ Q^0.4, one knob (depth scale, 0.5-4, log), 8 BO runs, odd/even folds.

| case | best scale vs true best | compressor named | verdict |
|---|---|---|---|
| slope effect planted (depth × e^(−20·S)) | 1.128 vs 1.132 | `grade` (1.66 bits/reading saved, transfers) | MISSING PHYSICS |
| no slope effect | 1.703 vs 1.723 | nothing | NOTHING NAMED |

In the planted case the scale knob settled at 1.13, not the 1.7 it would take with no slope: a lone knob soaks up
part of a missing term, and only the compressor read at the tuned setting shows the rest.

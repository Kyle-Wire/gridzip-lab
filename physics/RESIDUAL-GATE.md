# The residual gate: how a model's error becomes a lead (10 Dec 2026)

Adopted by Kyle on 10 Dec 2026 for every engine (HeatSim, FloodSim, WindSim, FireSim and anything added later).
Each engine's agent notes point here. The tools are in `physlib/`; the evidence for each rule is in
`physics/FINDINGS-37.md` and `physics/FINDINGS-38C.md`.

## 1. Keep the residual table, not just the score

Every validation run writes its residuals with the key inputs beside them: one row per scored point, plus a sidecar that
says what each column is. The format is described at the top of `physlib/residuals.py` (schema
`physlib-residual-table/1`). In short: the residual column and its sign in words, the unit, the column naming the
independent unit (event, city, fire, gauge, storm), optional coordinates and time order, and for each input whether it
was built from the measurement (`uses_obs`). The sidecar also carries the bucket: DEV, TEST, SEALED or SANDBOX. The reader
refuses TEST and SEALED tables unless told to open them.

`python -c "from physlib import residuals as R; print(R.check('table.csv'))"` lists what is wrong with a table.

## 2. No lead without the gate

`physlib.residuals.gate(table)` is the default check. An input becomes a lead only if all three hold:

1. it is not built from the measurement;
2. it survives a group-aware chance check (`physlib.scan.screen` with groups; per-pixel tables are first cut into
   36 rotated map tiles per group with `physlib.causal.blocked`), family p at most 0.05;
3. the forecast drop in typical miss if it were fixed (`physlib.causal.gain_forecast`, capped at the input's physical
   limit when there is one) reaches the bar the engine's thread set, by default 10 % of the typical miss.

The gate also plants a moderate effect in the table and reports how often it finds it. A "not found" from a table that
misses planted effects is weak evidence: it needs more independent groups, not more terms.

Before a fix is built on a lead, write the forecast gain and its range down (`physics/sweep38/calibration.py`), then
score it when the result lands. After every fix that lands, forecast again on the new table.

## 3. Row-shuffle checks are historical

The one-level row shuffle (`physlib.guards.null_search` without `clusters=`, the `row` level of `scan.screen`) calls
planted noise a signal 56 to 76 % of the time on grouped data and 100 % on map-neighbor rows. It stays in the code so old
results can be reproduced. New analyses use the group-aware forms; `null_search` warns when called without clusters.

## 4. Inputs before physics

For a large residual, first ask how much of it the inputs alone could produce with the engine held fixed:
`physlib.inputmc.input_budget(model, inputs, spreads, obs)` perturbs the dominant inputs (ground height, cover fraction,
roof drainage, roughness, station choice ...) by their stated uncertainty and compares the spread with the residual.
"inputs first" means better inputs come before new process code; "structure remains" means the residual is larger than
the inputs explain and the gate's leads are worth a switch. The engine thread supplies `model` (the engine itself on a
small case, or a cheap stand-in); nothing is fitted.

## 5. Rollout terms for time-stepping models only

Models that step forward on their own output (the hurricane forecast model, future emulators) also report the six
rollout terms of Protocol 45G (`drift`, `walk`, `feedback`, `saturate`, `accel`, `through`; `physlib/rollout_terms.py`,
gridzip-lab PR 57) whenever a learned or hybrid component is scored. Steady or event-replay engines do not need them.

## 6. Ideas travel, code does not

Findings, formats and term definitions move freely between gridzip-lab and the engines. Source code does not: an
engine that wants a diagnostic writes its own (HeatSim is clean-room; `lpaq1g/` and `cmix-graft/` here are GPL). The
engine side of this gate is a writer for the residual table, written in the engine's own code.

## Where each engine stands

| engine | residual table today |
|---|---|
| FloodSim | `npm run validate` writes `benchmarks/validation/residuals/marks.csv` (+ sidecar) from each case's scored marks |
| HeatSim | sensor-hour tables from `validation/` scripts (parquet, heat thread); sidecar to be added |
| WindSim | `score.json` per benchmark run with residual and wall context; sidecar to be added |
| FireSim | `results/error_tables/*.npz` per fire; sidecar to be added |

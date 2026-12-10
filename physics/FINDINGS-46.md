# Findings 46: anchor station QC (A14): PASS (hygiene)

physics/heatc3/p46_qc.py, results/physics/p46_qc.json. Raw RMSE all hours, plain median -> QC (K):
DEV pooled 1.732 -> 1.700 (-0.032); Zurich 2.020 -> 1.957 (-0.063, drops LAEGEREN); every other DEV city unchanged
(nothing dropped). Melbourne (spent, reported only) 1.296 -> 1.146 (-0.150; drops 94864 MELBOURNE ESSENDON);
afternoon 1.735 -> 1.383, morning 1.337 -> 1.232, night/evening -0.02. Rule met (no DEV city worse) -> PASS.
Compressor forecasts: DEV 0.00 (-0.01..+0.02) -> outside, better (Zurich's median did not fully ignore the ridge);
Melbourne 0.04 (0.01-0.08) -> outside, better.
Next: put the QC into HeatSim's own anchoring (simulate.run) behind a switch (off = 0.7.0), so runs and scoring agree;
then it rides with the night fix to the next exam. Fresh cities with 3+ stations are needed to test the 1.5 K line.

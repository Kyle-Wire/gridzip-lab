# Hurricane intensity compressor tables (WindSim cycle 2 triage, 10 Dec 2026)

First intensity tables for the compressor (the Protocol 38 sweep had none). Built by WindSim `hurricane/c2/compress.py`
(copied here as `compress_windsim.py`), run with physlib `scan` and `causal` from gridzip-lab PR 53.

- I1: v0 intensity on our own r8 fields, Atlantic 2018-21, 1,427 rows / 73 storms, 24/48/72 h. y = real − forecast peak wind (kt).
- I2: v1 on our r8 fields, Atlantic 2023-25, 889 rows / 43 storms, with inner-core IR and ocean heat inputs.

Verdict: the storm-out ceiling is below zero in both tables, and every input's gain forecast is about 0 kt. NHC's own
forecast, used as a marker, would cut 2.3 kt (1.4 to 3.6) off a 9.5 kt typical miss. Fast strengtheners (45 kt or more in
72 h) carry 35 to 50 % of the 72 h squared miss. Reuse: add these as `hurricane_intensity_*` builders when PR 53's sweep
tables merge. Write-up: WindSim `docs/validation/hurricane/CYCLE-2-TRIAGE.md`.

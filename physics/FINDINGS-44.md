# Findings 44: station-height correction of the anchor: FAIL

Rescore of c3f (half pair + night exchange 0.4) with ISD readings lapse-corrected (0.0065 K/m) to the network's median
sensor height before the hourly median (physics/heatc3/p44_lapse.py; results/physics/p44_lapse.json). Check: with
gamma 0 the script reproduces c3f (1.7321 vs 1.7323 K).

Pooled -0.016 K (line 0.05); windows night +0.015, morning -0.035, afternoon -0.043, evening +0.013 K; Zurich -0.046,
Bern +0.071 (Bern-Zollikofen/Muehleberg corrected down 0.27-0.45 K), Biel +0.034. FAIL.
Why so small: the median over 5 Zurich stations already ignores Laegeren (-5.0 K afternoons, +2.6 K correction);
Fluntern's +0.75 K moves the median only ~0.1-0.2 K. Most of Zurich's -1.2 K afternoon level is the model station
being warmer than every Zurich station, airport included (Kloten -0.75 K): the daytime station-node excess of
cycle 1, which the half pair only half removes. Not pursued as a switch.

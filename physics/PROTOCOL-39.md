# Protocol 39: heat cycle 2, fix 1: correct street-sensor sun (radiation shield) error in the scoring

Written 10 December 2026 (about 14:20 UTC), before the sandbox or any rescoring below was run. Kyle (10 Dec): "start
cycle 2 with the heat", following the order research, compressor, sandbox, then real data, at places picked for the
problem. HeatSim 0.7.0 stays frozen: this changes how sensors are scored, not model output. Spent (DEV) data only.

## Research (done)
- Protocol 38: per-sensor sun response is instant (no 2 h lag, no evening carry-over), and NYC light-pole sensors read
  2.9 K per kW/m2 hotter in sun than street-tree sensors. Verdict fixed beforehand: mostly sensor radiation error.
- Nakamura & Mahrt (AMS P6.5, naturally ventilated multi-plate shield): error = C1 + C2 . X, X = S / (rho cp T U),
  linear term enough; daytime errors up to ~2 C in calm sun. Anderson & Baumgartner 1998 (JTECH 15, 157): error =
  a S / (C U^m + h0), m 1.6-1.8, up to 3.4 C in low wind and strong sun. Liu et al. 2023 (Atmosphere 14, 523):
  conventional shields up to ~1 C.
## Compressor (done): Protocol 38 names `sensor_rad` on the 7 DEV cities (5 of 7, clustered p 0.05).

## The correction (off by default, `shield=False` = today's scoring, bit-identical)
Per sensor i, on its departure from the network's hourly mean, d_i(t), fit on ODD days only:
d_i = a_day + a_night + c_i . X(t) + k_i . L(t), X = S / (rho cp T U) with S ERA5 shortwave, U = max(ERA5 10 m wind, 0.5),
L = S passed through a 3 h exponential lag (stored heat, so real sunlit-street warmth is not removed). The corrected
observation on EVEN days is obs_i - (c_i - median_net c) . X: only the instant part, and only relative to the network,
so the network-mean (city-wide) error that judges HeatSim is untouched.

## Sandbox (before real data). Pass rule written now
One synthetic network, 60 sensors, real S, U, T from Bern 2019 forcing. Truth street air = shared signal + real shade
term r_i . L(t) (lagged, stored heat, r_i ~ N(0, 1 K per kW/m2)). Obs = truth + shield error e_i . X (e_i spread so the
error reaches ~1-3 K in calm sun) + noise 0.3 K. Pass: correction removes >= 80 % of the planted shield-error variance
AND keeps >= 70 % of the planted real-shade variance AND the network mean changes by < 0.01 K. Second case: no shield
error planted (shade only): must remove < 10 % of the shade variance.

## Fast loop on spent data (only after the sandbox passes)
Targeted first: NYC 2018 and 2019 (mount metadata: the direct test) and the two sunniest networks by mean daytime S.
Then all 13 networks. One-line pass rule: on even days, sensor-to-sensor RMS spread (of model-minus-obs departures)
falls >= 20 % in >= 9 of 13 networks AND the NYC tree-vs-pole gap in sun gain shrinks >= 70 % in both years AND the
city-hour mean error changes by < 0.05 K everywhere. Pass -> port to HeatSim validation as an off-by-default scoring
switch and log in the test ledger; fail -> report and drop.

## Amendment A1 (10 Dec 2026, about 14:35 UTC, after the first sandbox run)
The sandbox caught an implementation bug: subtracting (c_i - median c) . X moved the network mean by up to 0.06 K
(rule: < 0.01 K), because mean c != median c and sensors drop in and out. Fix, matching the stated intent ("only relative
to the network"): subtract c_i . X minus its hourly mean over the sensors present that hour. Pass rules unchanged.
First-run numbers are kept in results/physics/p39_sandbox_run1.json.

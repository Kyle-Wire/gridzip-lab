# Protocol 45: distance-weighted anchor (compressor rule A13), all hours, DEV + Melbourne

Written 10 Dec 2026, 4:32 PM ET, before scoring. Rule from the compressor thread (gridzip-lab ce9446d, PROTOCOL-38C
A13, fitted with Melbourne afternoons in view): ISD stations within 1 km of each other are averaged into one; the
hourly level is the weighted median of (ISD - model station) with weight exp(-d / 5 km), d = station to network
centre (run attrs lat/lon). Applied in scoring to c3f (7 DEV) and the Melbourne night04 run (TEST-H3, now DEV).

Pass rule (fixed now): Melbourne pooled raw RMSE >= 0.05 K better, AND on the 7 DEV cities pooled not worse and no
city worse by more than 0.02 K. Melbourne is spent and the weighting length was chosen on it, so a pass only earns a
held-out test on another coastal network, not adoption. Compressor forecasts on record: Melbourne gain 0.13 K
(0.03-0.25); DEV 0.00 (+-0.03), ~45 % chance a city is worse by > 0.02 K.

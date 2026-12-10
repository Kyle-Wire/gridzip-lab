# Protocol 46: anchor station QC (compressor rule A14, gridzip-lab 514e193), DEV + Melbourne

Written 10 Dec 2026, 4:36 PM ET, before scoring. Rule (A14): in a city with 3+ ISD stations, for each station its
increment minus the median increment of the other stations, averaged over the run in each window (night, morning,
afternoon, evening); drop it if any window's mean departure exceeds 1.5 K; then the plain hourly median of the rest.
1.5 K was set with these cities in view (a fit). Applied in scoring to c3f (7 DEV) and Melbourne night04 (spent).
Pass rule (fixed now): DEV pooled not worse and no DEV city worse by more than 0.02 K; Melbourne reported only.
Hygiene rule, not a physics fix: a pass means it goes into the anchoring rule as a candidate switch, nothing more.

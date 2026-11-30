"""Fire terms from the 30 Nov 2026 literature review (PROTOCOL-20 part F), for the next fire search after the blind score.

Not used by any search yet. Add to physlib.terms.FIRE on the fire branch under a new PROTOCOL-FIRE amendment, written
before the search, and never on the blind fires before they are scored. ctx keys are per cell (T1/T2) or per house (T3).
Every source here was opened on 30 Nov 2026; see model-research/WIND-FIRE-GROUND-RESEARCH.md. Written fresh for SPARC.
"""
from __future__ import annotations

import numpy as np

from .engine import Term


def _c(a): a = np.asarray(a, np.float64); return a - a.mean()


FIRE_RESEARCH = [
    # --- house loss (T3) ---
    Term("ssd", "fire", "b · ln(SSD / 10 m)", "structure separation distance to the nearest other building: the single "
         "strongest driver of loss in California's WUI (Zamanialaei et al. 2025, Nat. Commun. 16:8041)", ("ssd_m",),
         lambda c: _c(np.log(np.maximum(np.asarray(c["ssd_m"], float), 1.0) / 10.0)), group="house"),
    Term("ssd_close", "fire", "b · [SSD < 9.6 m]", "within NIST's radiant-ignition distance for a burning house wall at 4 m/s "
         "wind (NIST IR 8436, 2022: 9.6 m wall, 8.3 m eaves; embers not included)", ("ssd_m",),
         lambda c: _c((np.asarray(c["ssd_m"], float) < 9.6).astype(float)), group="house"),
    Term("house_neighbours_lost", "fire", "b · share of buildings within 30 m that burned before this one",
         "house-to-house spread once the fire is inside the town (the flat rate misses the cascade)", ("nbr_lost",),
         lambda c: _c(c["nbr_lost"]), group="house"),
    Term("year_built", "fire", "b · [built before 2008]", "older construction (before California's WUI building code, "
         "Chapter 7A, took effect) loses more; year built and siding carried weight in Zamanialaei et al. 2025",
         ("pre2008",), lambda c: _c(c["pre2008"]), group="house"),
    # --- spread (T1/T2) ---
    Term("fuel_vintage", "fire", "b · years between the LANDFIRE fuel date and the fire", "stale fuels: East Troublesome's "
         "fuels were years old and showed healthy pine where beetles had killed it (NCAR / DeCastro, via 9News); refreshing "
         "fuel from Sentinel-1/2 'captured 40% more of the observed burned area'", ("fuel_age_y",),
         lambda c: _c(c["fuel_age_y"]), group="fuel"),
    Term("mpb_threshold", "fire", "b · [MPB mortality ≥ 25 %]", "canopy consumption jumps once beetle mortality passes about "
         "25 % at moderate surface intensity (Hoffman et al. 2013, For. Sci. 59:390, Table 3; +25 % crown intensity per 10 % "
         "mortality)", ("mpb_mortality",), lambda c: _c((np.asarray(c["mpb_mortality"], float) >= 0.25).astype(float)),
         group="fuel"),
    Term("crown_underprediction", "fire", "b · crown fraction burned (model) · [conifer]", "Rothermel + Van Wagner crown "
         "linkages carry 'an inherent underprediction bias' and unsubstantiated crown-fraction-burned functions (Cruz & "
         "Alexander 2010, IJWF 19:377)", ("cfb", "conifer"), lambda c: _c(np.asarray(c["cfb"], float) * np.asarray(c["conifer"], float)),
         group="crown"),
    Term("stall_no_spot", "fire", "b · hours the model front stood still while the record advanced", "a front that stalls "
         "where the real fire kept running: WRF-Fire without spotting stalled before Paradise (Shamsaei et al. 2023, IJWF)",
         ("stall_h",), lambda c: _c(c["stall_h"]), group="spot"),
]

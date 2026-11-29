"""Hurricane intensity error terms ('intensity' domain), added 29 Nov 2026 for WindSim Part I-DA (dry air).

Residual convention: r = (observed − forecast change in peak wind, kt) / its fit-season standard deviation, one row per
forecast start at one lead. Inputs are along-track means from the start to the lead unless named _0:
  chi      mid-level entropy deficit (s*m − sm)/(s*SST − sb) at 600 hPa (Tang and Emanuel 2012 form)
  vi       ventilation index Vs·chi/PI;  vpi_gap  ventilated PI minus the start intensity (kt)
  rhmd     700-500 hPa RH in the 200-800 km ring (%); rh_ahead, rh_dsl, rh_min4  the same in the half ahead of the
           motion, the downshear-left quadrant and the driest quadrant;  pw  precipitable water (mm)
  shr      850-200 hPa shear (kt);  v0  start intensity (kt);  pot  PI − v0 (kt);  land  share of the path over land
  lat      start latitude;  dv12  the last 12 h change (kt)
Forms are the published ones where we opened a source (ventilation index and ventilated PI, restated in Chavas,
Camargo and Tippett, arXiv 2404.01572); the rest are plain physical shapes with free coefficients. Competing non-dry
terms are included so the search can answer "not dry air".
"""
import numpy as np

from .engine import Term
from .terms import DOMAINS


def _dry(rh): return (100.0 - np.asarray(rh, float)) / 50.0


INTENSITY = [
    # ------------------------------------------------------------- dry air
    Term("entropy_deficit", "intensity", "b · χm", "dry mid-levels (a large entropy deficit) stop strengthening more than the model allows",
         ("chi",), lambda c: c["chi"] / 0.3, group="dry_level"),
    Term("ventilation", "intensity", "b · VI,  VI = Vs·χm/PI", "shear carries dry air into the core (ventilation) and the model under-counts it",
         ("vi",), lambda c: c["vi"] / 0.05, group="ventilation"),
    Term("ventilation_log", "intensity", "b · ln VI", "ventilation acts on a log scale (small VI barely matters, large VI kills)",
         ("vi",), lambda c: np.log(np.clip(c["vi"], 1e-3, None) / 0.02), group="ventilation"),
    Term("ventilation_threshold", "intensity", "b · max(0, VI − VI₀)", "ventilation only hurts above a threshold VI₀",
         ("vi",), lambda c: (lambda a: np.maximum(c["vi"] - a, 0.0) / 0.05), family=(0.005, 0.12, True), group="ventilation", unit="VI"),
    Term("ventilated_pi", "intensity", "b · (vPI − V₀)", "the ceiling is the ventilated PI, not the plain PI",
         ("vpi_gap",), lambda c: c["vpi_gap"] / 50, group="ceiling"),
    Term("dry_ring", "intensity", "b · (100 − RH₅₋₇)", "the mid-level ring is dry and the model's linear RH term is too weak",
         ("rhmd",), lambda c: _dry(c["rhmd"]), group="dry_level"),
    Term("dry_ahead", "intensity", "b · (100 − RH ahead)", "dry air in the half of the ring the storm is moving into",
         ("rh_ahead",), lambda c: _dry(c["rh_ahead"]), group="dry_where"),
    Term("dry_downshear_left", "intensity", "b · (100 − RH downshear-left)", "dry air where shear wraps it into the core (downshear-left)",
         ("rh_dsl",), lambda c: _dry(c["rh_dsl"]), group="dry_where"),
    Term("dry_pocket", "intensity", "b · (100 − min quadrant RH)", "a dry pocket on any side, which a ring mean averages away",
         ("rh_min4",), lambda c: _dry(c["rh_min4"]), group="dry_where"),
    Term("dry_contrast", "intensity", "b · (RH ring − min quadrant RH)", "lopsided moisture (dry on one side) hurts more than the mean says",
         ("rhmd", "rh_min4"), lambda c: (np.asarray(c["rhmd"]) - np.asarray(c["rh_min4"])) / 20, group="dry_where"),
    Term("precipitable_water", "intensity", "b · PW", "the column holds too little water to feed the storm", ("pw",), lambda c: (np.asarray(c["pw"]) - 45) / 10),
    Term("dry_x_shear", "intensity", "b · (100 − RH) · Vs", "dryness and shear together (the entrainment product)", ("rhmd", "shr"),
         lambda c: _dry(c["rhmd"]) * np.asarray(c["shr"]) / 20, group="ventilation"),
    Term("dry_x_weak", "intensity", "b · (100 − RH) / V₀", "weak storms are more easily choked by dry air", ("rhmd", "v0"),
         lambda c: _dry(c["rhmd"]) * 50.0 / np.maximum(c["v0"], 20)),
    # ------------------------------------------------------------- competing (not dry air)
    Term("pot_squared", "intensity", "b · (PI − V₀)²", "growth toward the ceiling is not linear (LGEM-type)", ("pot",),
         lambda c: (np.asarray(c["pot"]) / 50) ** 2, group="ceiling"),
    Term("shear_strength", "intensity", "b · Vs · V₀", "shear hurts strong storms differently", ("shr", "v0"), lambda c: c["shr"] * c["v0"] / 2000),
    Term("land_path", "intensity", "b · land share", "time over land is handled badly", ("land",), lambda c: c["land"]),
    Term("latitude", "intensity", "b · max(0, φ − 25°)", "north of 25° (cooler water, westerlies, transition)", ("lat",),
         lambda c: np.maximum(np.asarray(c["lat"]) - 25.0, 0.0) / 10),
    Term("start_strength", "intensity", "b · V₀", "the model regresses strong (or weak) storms too far to the mean", ("v0",), lambda c: c["v0"] / 100),
    Term("momentum", "intensity", "b · ΔV₁₂", "recent strengthening carries on more (or less) than modelled", ("dv12",), lambda c: c["dv12"] / 20),
]
DOMAINS.update({"intensity": INTENSITY})

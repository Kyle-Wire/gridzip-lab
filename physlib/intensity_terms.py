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


# =================================================================== Part I-B (29 Nov 2026): inner core, ocean, growth
# Extra inputs (all known at the forecast start, so every term is forecast-ready):
#   ir_in    share of GridSat-B1 IR pixels within 100 km colder than −50 °C;  ir_min  coldest IR within 100 km (K)
#   ir_asym  max − min over four 50-200 km quadrants of the share colder than −50 °C;  ir_eye  mean IR ≤ 25 km minus
#            25-75 km (K, > 0 for a warm eye);  ir_d12  12 h change of ir_in
#   ohc      heat above the 26 °C isotherm (kJ/cm², NG-GODAS daily analysis at the start, along the track);  d26  depth
#            of the 26 °C isotherm (m);  t100_gap  empirical ceiling from the top-100 m mean temperature minus V₀ (kt)
#   speed    storm translation speed at the start (km/h);  pi  our potential intensity along the track (kt)
def _ratio(c): return np.clip(np.asarray(c["v0"], float) / np.maximum(np.asarray(c["pi"], float), 30.0), 0.05, 1.6)


INTENSITY_B = [
    # ------------------------------------------------------------- inner core (satellite IR)
    Term("core_convection", "intensity", "b · cold share ≤ 100 km", "deep convection over the centre now means strengthening the environment does not show",
         ("ir_in",), lambda c: (np.asarray(c["ir_in"]) - 0.5) / 0.3, group="core"),
    Term("cold_tops", "intensity", "b · (200 K − coldest IR)", "very cold cloud tops at the core (vigorous updrafts)",
         ("ir_min",), lambda c: (200.0 - np.asarray(c["ir_min"])) / 10, group="core"),
    Term("lopsided_cloud", "intensity", "b · quadrant spread of cold cloud", "an asymmetric cloud shield (shear or dry air already acting) holds the storm back",
         ("ir_asym",), lambda c: np.asarray(c["ir_asym"]) / 0.3, group="core_shape"),
    Term("warm_eye", "intensity", "b · (T eye − T ring)", "a clear warm eye marks a mature core, near its ceiling",
         ("ir_eye",), lambda c: np.asarray(c["ir_eye"]) / 20, group="core_shape"),
    Term("core_trend", "intensity", "b · Δ12h cold share", "convection over the centre growing in the last 12 h",
         ("ir_d12",), lambda c: np.asarray(c["ir_d12"]) / 0.3, group="core"),
    Term("core_x_room", "intensity", "b · cold share · (1 − V₀/PI)", "core convection matters only when there is room to grow",
         ("ir_in", "v0", "pi"), lambda c: (np.asarray(c["ir_in"]) - 0.5) / 0.3 * (1 - _ratio(c)), group="core"),
    # ------------------------------------------------------------- ocean (daily analysis)
    Term("ocean_heat", "intensity", "b · OHC₂₆", "deep warm water feeds the storm beyond what SST says", ("ohc",),
         lambda c: (np.asarray(c["ohc"]) - 50) / 30, group="ocean"),
    Term("warm_layer_depth", "intensity", "b · D26", "a deep warm layer resists the cold wake", ("d26",),
         lambda c: (np.asarray(c["d26"]) - 60) / 30, group="ocean"),
    Term("mixed_ceiling", "intensity", "b · (MPI(T100) − V₀)", "the ceiling set by the top-100 m temperature (mixing-aware) rather than SST",
         ("t100_gap",), lambda c: np.asarray(c["t100_gap"]) / 50, group="ceiling"),
    Term("slow_cold_wake", "intensity", "b · max(0, 60 − D26) / speed", "a slow storm over a shallow warm layer stirs up cold water under itself",
         ("d26", "speed"), lambda c: np.maximum(60.0 - np.asarray(c["d26"]), 0.0) / 30 * 18.0 / np.maximum(np.asarray(c["speed"]), 7.0),
         group="ocean"),
    # ------------------------------------------------------------- growth law (LGEM-type)
    Term("growth_brake", "intensity", "b · (V₀/PI)ⁿ · V₀", "growth slows as the storm nears its ceiling, with a power n (logistic growth)",
         ("v0", "pi"), lambda c: (lambda n: _ratio(c) ** n * np.asarray(c["v0"], float) / 100), family=(0.5, 6.0, False),
         group="ceiling", unit="n"),
    Term("logistic_room", "intensity", "b · V₀ · (1 − V₀/PI)", "plain logistic growth: fastest halfway to the ceiling",
         ("v0", "pi"), lambda c: np.asarray(c["v0"], float) * (1 - _ratio(c)) / 50, group="ceiling"),
] + [t for t in INTENSITY if t.name in ("pot_squared", "shear_strength", "land_path", "latitude", "start_strength", "momentum",
                                        "dry_ring", "dry_pocket")]
DOMAINS.update({"intensity_b": INTENSITY_B})

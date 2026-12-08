"""The curated term library: known physical terms per domain, each a formula a model's errors might follow.

A term reads named inputs from a case's context (ctx) and is skipped when they are missing, so one library serves
every case of its domain. Forms are the standard textbook ones (neutral log law, power law, weir and orifice laws,
OHM storage hysteresis, hinge and step models for InSAR series); constants that a model might have wrong are left
free as a coefficient or a one-parameter family. Residual conventions (fixed per domain):
  wind    r = ln(measured / model speed)
  heat    r = measured - model air temperature (K)
  flood   r = ln(measured or reference / model) for an exchange flow or capture share
  ground  r = measured series - the chain's fitted model (mm), one cell's time series, or truth - chain rate (mm/yr)
"""
import numpy as np

from .engine import Term

G0 = 9.81


def _c(a): a = np.asarray(a, np.float64); return a - a.mean()


def _harm(x, period):
    w = 2 * np.pi * np.asarray(x, np.float64) / period; return np.column_stack([np.sin(w), np.cos(w)])


def _onehot(labels):
    labels = np.asarray(labels); u = sorted(set(labels.tolist()))
    return np.column_stack([(labels == v).astype(float) for v in u[1:]]) if len(u) > 1 else np.zeros((len(labels), 0))


# ============================================================================================================ wind
WIND = [
    Term("contrast", "wind", "β · ln(U_model / U_ref)", "the model exaggerates (β<0) or flattens (β>0) its own speed-ups",
         ("lp",), lambda c: c["lp"]),
    Term("log_law_z0", "wind", "ln[ ln(z / (a·z0)) / ln(z / z0) ]", "the roughness length is wrong by a factor a",
         ("z", "z0"), lambda c: (lambda a: np.log(np.log(c["z"] / (a * c["z0"])) / np.log(c["z"] / c["z0"])))
         , family=(0.1, 10.0, True), fixed=True, group="roughness", unit="× z0"),
    Term("power_law", "wind", "Δα · ln(z / z_ref)", "the profile exponent is wrong", ("z", "zref"),
         lambda c: np.log(c["z"] / c["zref"]), group="profile"),
    Term("displacement", "wind", "ln[ ln((z − d) / z0) / ln(z / z0) ]", "a missing zero-plane displacement d",
         ("z", "z0"), lambda c: (lambda d: np.log(np.log(np.maximum(c["z"] - d, 1.01 * c["z0"]) / c["z0"]) / np.log(c["z"] / c["z0"]))),
         family=(0.0, 6.0, False), fixed=True, unit="m"),
    Term("gust_factor", "wind", "g · 1 / ln(z / z0)", "gusts scale with turbulence intensity I ≈ 1/ln(z/z0) (peak factor g wrong)",
         ("z", "z0"), lambda c: 1.0 / np.log(c["z"] / c["z0"]), group="roughness"),
    Term("fetch_decay", "wind", "A · exp(−x / L)", "an entrance or internal boundary layer: the miss decays with distance x",
         ("fetch",), lambda c: (lambda L: np.exp(-c["fetch"] / L)), family=(0.25, 16.0, True), group="fetch", unit="L"),
    Term("fetch_linear", "wind", "b · x", "the miss grows steadily with distance into the array", ("fetch",), lambda c: c["fetch"], group="fetch"),
    Term("canyon_along", "wind", "δ · [street along the wind]", "channelling along streets is off", ("along",), lambda c: c["along"]),
    Term("canyon_cross", "wind", "δ · [street across the wind]", "sheltering in cross streets is off", ("cross",), lambda c: c["cross"]),
    Term("height_ratio", "wind", "b · H_c / H", "a taller neighbour changes the flow more than the model says", ("hc",), lambda c: c["hc"]),
    Term("corner", "wind", "δ · [near a tall corner]", "corner jets / downwash are off", ("corner",), lambda c: c["corner"]),
    Term("contrast_along", "wind", "β · [along] · ln(U/U_ref)", "speed-up contrast differs in along-wind streets",
         ("lp", "along"), lambda c: c["lp"] * c["along"]),
    Term("fetch_decay_along", "wind", "A · [along] · exp(−x/L)", "entrance decay only in along-wind streets",
         ("fetch", "along"), lambda c: (lambda L: c["along"] * np.exp(-c["fetch"] / L)), family=(0.25, 16.0, True), group="fetch_along", unit="L"),
    Term("turbulence_k", "wind", "½ ln(1 + a·(k-ratio))", "the measured speed includes turbulence the model's mean leaves out",
         ("kq",), lambda c: (lambda a: 0.5 * np.log1p(a * c["kq"])), family=(0.0, 3.0, False), fixed=True),
    Term("station_bias", "wind", "δ · (station's mean miss in its other events)", "a per-station siting or instrument offset",
         ("stn_loo",), lambda c: c["stn_loo"]),
    Term("elevation", "wind", "b · Δz_station", "station height above its surroundings (hill speed-up or mountain sheltering)",
         ("dz",), lambda c: c["dz"]),
    Term("direction", "wind", "a·sin θ + b·cos θ", "the miss depends on wind direction (upwind terrain or exposure)",
         ("dirn",), lambda c: _harm(c["dirn"], 360.0)),
    Term("stability", "wind", "a·sin(2πh/24) + b·cos(2πh/24)", "day/night stability changes gusts the neutral model misses",
         ("hour",), lambda c: _harm(c["hour"], 24.0)),
    Term("season", "wind", "a·sin(2πm/12) + b·cos(2πm/12)", "a seasonal miss (storm type, foliage roughness)",
         ("month",), lambda c: _harm(c["month"], 12.0)),
]

# ============================================================================================================ heat
HEAT = [
    Term("radiation", "heat", "a · sin(e)⁺", "daytime heating by sunlight is too strong or weak", ("sun",), lambda c: c["sun"], group="sun"),
    Term("radiation_lag", "heat", "a · sin(e)⁺ at t − τ", "sunlight's heating arrives late or early by τ hours", ("sun_at",),
         lambda c: (lambda tau: c["sun_at"](tau)), family=(-3.0, 6.0, False), group="sun", unit="h"),
    Term("storage_hysteresis", "heat", "a · d sin(e)⁺ / dt", "heat storage releases with a phase lag (OHM a2 term)", ("sun_at",),
         lambda c: (c["sun_at"](-0.5) - c["sun_at"](0.5))),
    Term("amplitude", "heat", "a · (T_model − daily mean)", "the model's daily swing is too large (a<0) or small (a>0)", ("Tm", "dayid"),
         lambda c: c["Tm"] - _groupmean(c["Tm"], c["dayid"])),
    Term("timing_shift", "heat", "δ · dT_model / dt", "the model's daily cycle runs late (δ>0, h) or early", ("dTm",), lambda c: c["dTm"]),
    Term("wind_mixing", "heat", "a · sin(e)⁺ / U", "daytime mixing: light-wind days heat more than modelled", ("sun", "W"), lambda c: c["sun"] / c["W"]),
    Term("night_decoupling", "heat", "a · [night] / U", "calm nights decouple and cool more", ("sun", "W"), lambda c: (c["sun"] <= 0) / c["W"]),
    Term("sky_cooling", "heat", "a · [night] · (1 − cloud)", "clear nights radiate more heat away", ("sun", "cloud"),
         lambda c: (c["sun"] <= 0) * (1 - c["cloud"])),
    Term("cloud_shading", "heat", "a · sin(e)⁺ · cloud", "clouds cut sunlight more or less than modelled", ("sun", "cloud"), lambda c: c["sun"] * c["cloud"]),
    Term("humidity", "heat", "a · (T_dew − mean)", "moisture: evaporation or latent heat off", ("Td",), lambda c: _c(c["Td"])),
    Term("vegetation_et", "heat", "a · sin(e)⁺ · f_veg", "evapotranspiration by trees and grass off by day", ("sun", "fveg"), lambda c: c["sun"] * c["fveg"]),
    Term("built_storage", "heat", "a · [night] · f_built", "roofs and paving release stored heat at night", ("sun", "fbuilt"),
         lambda c: (c["sun"] <= 0) * c["fbuilt"]),
    Term("station_offsets", "heat", "δ_s per station", "a siting offset at each station", ("station",), lambda c: _onehot(c["station"])),
    Term("diurnal_shape", "heat", "a·sin(2πh/24) + b·cos(2πh/24)", "a daily shape with no physics name (a gap the library can't name)",
         ("hour",), lambda c: _harm(c["hour"], 24.0), physics=False),
]


def _groupmean(v, gid):
    v = np.asarray(v, np.float64); gid = np.asarray(gid); out = np.empty_like(v)
    for g in set(gid.tolist()): m = gid == g; out[m] = v[m].mean()
    return out


# ============================================================================================================ flood
FLOOD = [
    Term("weir_exponent", "flood", "β · ln(h / h̄)", "flow follows a different power of depth than h^1.5", ("h",), lambda c: np.log(c["h"] / np.mean(c["h"]))),
    Term("orifice_transition", "flood", "−ln(h / h_t) for h > h_t", "the inlet drowns: weir becomes orifice (Q ∝ h^0.5) above h_t",
         ("h",), lambda c: (lambda ht: -np.log(np.maximum(c["h"], ht) / ht)), family=None, fixed=True, unit="m"),
    Term("datum", "flood", "1.5 · ln((h + δ) / h)", "the depth is measured from the wrong level by δ", ("h",),
         lambda c: (lambda d: 1.5 * np.log(np.maximum(c["h"] + d, 1e-6) / c["h"])), family=None, fixed=True, unit="m"),
    Term("approach_froude", "flood", "b · Fr", "approach velocity carries water past (or into) the inlet", ("Fr",), lambda c: c["Fr"]),
    Term("velocity_head", "flood", "b · ln(1 + V² / 2gh)", "the inlet sees the energy head, not only the depth", ("V", "h"),
         lambda c: np.log1p(c["V"] ** 2 / (2 * G0 * c["h"]))),
    Term("grade", "flood", "b · S_L", "the miss grows with street grade (shallower, faster flow)", ("SL",), lambda c: c["SL"], group="grade"),
    Term("manning_slope", "flood", "b · ln S_L", "the depth-slope exponent of Manning's law is off", ("SL",), lambda c: np.log(c["SL"]), group="grade"),
    Term("splash_over", "flood", "b · max(0, V − V0)", "above a splash-over speed V0 water jumps the grate", ("V",),
         lambda c: (lambda v0: np.maximum(0.0, c["V"] - v0)), family=None, unit="m/s"),
    Term("frontal_share", "flood", "b · E_o", "the frontal share of gutter flow (HEC-22) drives capture", ("Eo",), lambda c: c["Eo"]),
    Term("spread", "flood", "b · T", "flow spread across the street", ("T",), lambda c: c["T"]),
    Term("flow", "flood", "b · ln Q", "the miss scales with flow (a rating-curve shape error)", ("Q",), lambda c: np.log(c["Q"])),
    Term("rain_intensity", "flood", "b · ln i", "the miss depends on rain rate", ("rain",), lambda c: np.log(c["rain"])),
    Term("manning_n", "flood", "0.6 · ln(n_true / n_model)", "roughness n wrong: depth ∝ n^0.6 (wide channel)", ("n_ratio_log",),
         lambda c: 0.6 * c["n_ratio_log"]),
]


def flood_terms(ctx):
    """Families whose range depends on the data (transition depth, datum, splash-over speed)."""
    out = []
    for t in FLOOD:
        t = Term(**{**t.__dict__})
        if t.name == "orifice_transition" and "h" in ctx:
            h = np.asarray(ctx["h"]); t.family = (float(np.quantile(h, 0.1)), float(np.quantile(h, 0.9)), True)
        if t.name == "datum" and "h" in ctx:
            h = np.asarray(ctx["h"]); t.family = (-0.5 * float(h.min()), 1.0 * float(h.min()), False)
        if t.name == "splash_over" and "V" in ctx:
            v = np.asarray(ctx["V"]); t.family = (float(np.quantile(v, 0.1)), float(np.quantile(v, 0.9)), False)
        out.append(t)
    return out


# ============================================================================================================ ground
def _span(c): t = np.asarray(c["t"]); return float(t.min()), float(t.max())


GROUND = [
    Term("linear", "ground", "v · (t − t̄)", "the rate is wrong (reference offset or real motion)", ("t",), lambda c: c["t"]),
    Term("seasonal", "ground", "a·sin 2πt + b·cos 2πt", "an annual cycle (groundwater, thermal) is in the series", ("t",), lambda c: _harm(c["t"], 1.0)),
    Term("semiannual", "ground", "a·sin 4πt + b·cos 4πt", "a half-year cycle", ("t",), lambda c: _harm(c["t"], 0.5)),
    Term("onset", "ground", "v₂ · max(0, t − t₀)", "motion starts mid-record at t₀ (a sinkhole or new load)", ("t",),
         lambda c: (lambda t0: np.maximum(0.0, c["t"] - t0)), family=None, unit="year"),
    Term("jump_a", "ground", "s · H(t − t_j)", "a step on one date (reference pixel jump, unwrapping error)", ("t",),
         lambda c: (lambda tj: (c["t"] >= tj).astype(float)), family=None, unit="year"),
    Term("jump_b", "ground", "s · H(t − t_k)", "a second step on another date", ("t",),
         lambda c: (lambda tj: (c["t"] >= tj).astype(float)), family=None, unit="year"),
    Term("consolidation", "ground", "a · exp(−(t − t_start) / τ)", "settling that slows with time (consolidation after loading)", ("t",),
         lambda c: (lambda tau: np.exp(-(c["t"] - c["t"].min()) / tau)), family=(0.3, 10.0, True), unit="year"),
    Term("acceleration", "ground", "a · (t − t̄)²", "the rate changes steadily", ("t",), lambda c: (c["t"] - c["t"].mean()) ** 2),
    Term("thermal", "ground", "a · T_air(t)", "thermal expansion of structures follows air temperature", ("temp",), lambda c: c["temp"]),
]


def ground_terms(ctx):
    out = []
    lo, hi = _span(ctx)
    for t in GROUND:
        t = Term(**{**t.__dict__})
        if t.name in ("onset", "jump_a", "jump_b"): t.family = (lo + 0.3, hi - 0.3, False)
        out.append(t)
    return out


# Rate-level ground terms (one value per cell: truth - chain rate), from the chain's own outputs only
GROUND_RATE = [
    Term("late_rate", "ground", "b · (rate over last third − rate)", "the straight line misses a late change (onset)", ("late",), lambda c: c["late"]),
    Term("rate_change", "ground", "b · (rate 2nd half − rate 1st half)", "the rate changed mid-record", ("accel",), lambda c: c["accel"]),
    Term("shrink", "ground", "b · (rate − area mean)", "cell-to-cell detail is partly noise: shrink it", ("vel",), lambda c: c["vel"]),
    Term("noise_level", "ground", "b · series sd", "noisier cells are biased", ("std",), lambda c: c["std"]),
    Term("seasonal_amp", "ground", "b · seasonal amplitude", "seasonal motion leaks into the rate", ("amp",), lambda c: c["amp"]),
    Term("near_house", "ground", "δ · [within 250 m of the house]", "a local feature at the property", ("near",), lambda c: c["near"]),
    Term("distance", "ground", "b · distance to the house", "a smooth gradient across the area", ("dist",), lambda c: c["dist"]),
]

DOMAINS = {"wind": WIND, "heat": HEAT, "flood": FLOOD, "ground": GROUND, "ground_rate": GROUND_RATE}


# ============================================================================================================ v2 (PROTOCOL-7)
# Convective and stability terms for storm gusts, r = ln(measured gust / model gust). Standard forms written from
# memory (density-current speed, Bernoulli pressure-jump speed, downdraft speed from DCAPE, Businger-Dyer psi_m);
# the source papers were not opened, so every constant is a free coefficient.
G_H = G0 * 1000.0        # g times a nominal 1 km cold-pool depth; the depth's error goes into the coefficient
RHO = 1.2


def psi_m(zl):
    """Businger-Dyer stability correction for momentum: unstable (z/L < 0) and stable (z/L >= 0, -5 z/L)."""
    zl = np.asarray(zl, np.float64); x = np.power(np.maximum(1 - 16 * np.minimum(zl, 0), 1e-12), 0.25)
    un = 2 * np.log((1 + x) / 2) + np.log((1 + x ** 2) / 2) - 2 * np.arctan(x) + np.pi / 2
    return np.where(zl < 0, un, -5 * np.minimum(zl, 2.0))


CONVECTIVE = [
    Term("cold_pool", "wind", "b · √(g·h·ΔT⁺/T) / U_model", "the storm's cold pool pushes the gust beyond the model (density current)",
         ("dT", "Tk", "u_model"), lambda c: np.sqrt(G_H * np.maximum(c["dT"], 0) / c["Tk"]) / c["u_model"], group="outflow"),
    Term("pressure_jump", "wind", "b · √(2Δp⁺/ρ) / U_model", "a mesohigh pressure jump drives the outflow", ("dp", "u_model"),
         lambda c: np.sqrt(2 * np.maximum(c["dp"], 0) / RHO) / c["u_model"], group="mesohigh"),
    Term("downdraft", "wind", "b · √(2·DCAPE) / U_model", "downdraft strength (downdraft CAPE) adds to the gust", ("dcape", "u_model"),
         lambda c: np.sqrt(2 * np.maximum(c["dcape"], 0)) / c["u_model"], group="downdraft"),
    Term("instability", "wind", "b · √(2·CAPE) / U_model", "updraft instability (CAPE) organises stronger storms", ("cape", "u_model"),
         lambda c: np.sqrt(2 * np.maximum(c["cape"], 0)) / c["u_model"], group="instability"),
    Term("lapse_rate", "wind", "b · Γ₀₋₃ₖₘ", "steep low-level lapse rates mix momentum down", ("lapse",), lambda c: c["lapse"]),
    Term("dry_aloft", "wind", "b · (T − T_d)₇₀₀", "dry air aloft evaporates rain and drives the downdraft", ("dd700",), lambda c: c["dd700"]),
    Term("rain_loading", "wind", "b · ln(1 + rain rate)", "precipitation drag loads the downdraft", ("rain_mmh",), lambda c: np.log1p(c["rain_mmh"])),
    Term("mo_stability", "wind", "b · ψ_m(z/L) / ln(z/z0)", "surface-layer stability (Monin-Obukhov) changes the profile", ("zL", "z", "z0"),
         lambda c: psi_m(c["zL"]) / np.log(c["z"] / c["z0"]), group="stability"),
    Term("richardson", "wind", "b · Ri_b", "bulk stability (Richardson number) damps or frees the gust", ("ri_b",), lambda c: c["ri_b"], group="stability"),
    Term("storm_motion", "wind", "b · U_storm / U_model", "the storm's own motion adds to the outflow", ("u_storm", "u_model"),
         lambda c: c["u_storm"] / c["u_model"]),
    Term("convective_velocity", "wind", "b · w* / U_model", "boundary-layer convection (Deardorff w*) drives the gusts", ("w_star", "u_model"),
         lambda c: c["w_star"] / c["u_model"]),
]

# Tropical cyclone terms, r = ln(measured / model wind). Kaplan-DeMaria-style decay after landfall, written from memory.
TROPICAL = [
    Term("land_decay", "wind", "b · e^(−α·t_land)", "the storm weakens after landfall at a rate α the model has wrong", ("t_land",),
         lambda c: (lambda a: np.exp(-a * np.maximum(c["t_land"], 0.0))), family=(0.01, 0.5, True), group="decay", unit="1/h"),
    Term("radial_shape", "wind", "b · ln(r / R_max) for r > R_max", "the wind falls off with radius faster or slower than modelled",
         ("r_rmax",), lambda c: np.log(np.maximum(c["r_rmax"], 1.0)), group="radial"),
    Term("inner_core", "wind", "δ · [r < R_max]", "inside the eyewall radius the model is off", ("r_rmax",), lambda c: (c["r_rmax"] < 1).astype(float)),
    Term("motion_asymmetry", "wind", "b · cos(θ − θ_motion) · U_storm / U_model", "the right-front quadrant is stronger (storm motion)",
         ("theta_rel", "u_storm", "u_model"), lambda c: np.cos(np.radians(c["theta_rel"])) * c["u_storm"] / c["u_model"]),
    Term("sea_land", "wind", "b · f_land upwind", "friction over land upwind cuts the wind more than modelled", ("land_frac",), lambda c: c["land_frac"]),
]

HEAT_V2 = [
    Term("mixed_layer", "heat", "a · sin(e)⁺ / z_i", "a shallow daytime mixed layer heats more", ("sun", "zi"), lambda c: c["sun"] / c["zi"]),
    Term("advection", "heat", "a · U·∂T/∂x", "warm or cold air carried in by the wind", ("adv",), lambda c: c["adv"]),
    Term("soil_moisture", "heat", "a · sin(e)⁺ · (θ − θ̄)", "wet soil evaporates and cools the day", ("sun", "swc"), lambda c: c["sun"] * _c(c["swc"])),
]

WIND_FULL = WIND + CONVECTIVE + TROPICAL
DOMAINS.update({"wind_full": WIND_FULL, "heat_full": HEAT + HEAT_V2})

# ============================================================================================================ fire
# PROTOCOL-FIRE amendment A14. Inputs come from FireSim scripts/error_table.py. Residuals: T1 ln(observed / modelled
# arrival time); T2 +1 model-only burned, -1 record-only, 0 both; T3 observed - modelled destroyed share per block.
# Sources opened: Rothermel 1972 (INT-115: the wind factor is C·U^B, so a speed bias or a wrong exponent is a slope on
# ln U); Scott and Burgan 2005 (RMRS-GTR-153, fuel model groups); Albini 1979 (INT-56, spotting distance grows with
# wind and with the height of the burning canopy). The lee, calm, night and crew terms are plain indicators with no
# fitted physics inside them; their meaning lines say what a win would point at.
def _knots(c, key, kkey):
    v = np.asarray(c[key], float); kn = np.log(np.asarray(c[kkey], float))
    def f(a):
        x = np.clip(np.log(a), kn[0], kn[-1]); j = int(np.clip(np.searchsorted(kn, x) - 1, 0, len(kn) - 2))
        w = (x - kn[j]) / (kn[j + 1] - kn[j]); return (1 - w) * v[:, j] + w * v[:, j + 1]
    return f


FIRE = [
    Term("wind_speed", "fire", "β · ln U₁₀", "spread responds to wind more (β<0 in T1) or less than the model says, or the wind input is biased where it is strong",
         ("lnu",), lambda c: c["lnu"], group="wind"),
    Term("wind_aloft", "fire", "β · ln(U₈₅₀ / U₁₀)", "strong wind aloft that the surface analysis does not bring down to the fire",
         ("aloft",), lambda c: c["aloft"], group="aloft"),
    Term("lee_descent_1km", "fire", "b · (z upwind at 1 km − z)", "downslope wind: ground falling along the wind aloft", ("lee1",), lambda c: c["lee1"], group="lee"),
    Term("lee_descent_5km", "fire", "b · (z upwind at 5 km − z)", "downslope windstorm on the lee of a ridge", ("lee5",), lambda c: c["lee5"], group="lee"),
    Term("terrain_unresolved", "fire", "b · (z − z of the weather model)", "terrain the weather model's grid smooths away (ridge tops and canyon floors)",
         ("dz_model",), lambda c: c["dz_model"]),
    Term("wind_run", "fire", "b · cos(wind, line from ignition)", "heading against flanking and backing spread is out of balance", ("run",), lambda c: c["run"]),
    Term("calm_share", "fire", "b · share of hours with U₁₀ < 2 m/s", "creep and burnout in calm air (the model keeps a fire alive, or kills it, in light wind)",
         ("calm",), lambda c: c["calm"], group="calm"),
    Term("night_share", "fire", "b · share of hours at night", "night recovery of moisture and stable air", ("night",), lambda c: c["night"]),
    Term("crew_hours", "fire", "b · daylight hours after hour 9", "suppression: crews hold lines once they are in place", ("crew",), lambda c: c["crew"], group="crew"),
    Term("road_distance", "fire", "b · ln(distance to a road line)", "roads as lines crews hold or fire fails to cross", ("lnroad",), lambda c: c["lnroad"], group="crew"),
    Term("distance", "fire", "b · ln(distance from ignition)", "the miss grows or shrinks with the length of the run", ("lndist",), lambda c: c["lndist"]),
    Term("clock", "fire", "b · ln(observed hours)", "bookkeeping: the residual holds the observed time itself (not physics)", ("lnhours",), lambda c: c["lnhours"], physics=False),
    Term("fuel_grass", "fire", "δ · share of grass on the line", "grass spread rate is off", ("line_grass",), lambda c: c["line_grass"], group="fuel"),
    Term("fuel_shrub", "fire", "δ · share of shrub on the line", "shrub spread rate is off", ("line_shrub",), lambda c: c["line_shrub"], group="fuel"),
    Term("fuel_timber", "fire", "δ · share of timber on the line", "timber litter and understorey spread rate is off", ("line_timber",), lambda c: c["line_timber"], group="fuel"),
    Term("fuel_nonburnable", "fire", "δ · share of non-burnable on the line", "barriers stop or pass fire differently than modelled", ("line_nonburn",), lambda c: c["line_nonburn"], group="barrier"),
    Term("fuel_developed", "fire", "δ · share of developed land on the line", "fire through built-up land (houses as fuel) is off", ("line_developed",), lambda c: c["line_developed"], group="barrier"),
    Term("canopy_cover", "fire", "b · canopy cover on the line", "wind sheltering under canopy, or crown fire, is off", ("line_canopy",), lambda c: c["line_canopy"]),
    Term("slope_run", "fire", "b · tan²φ · cos(upslope, run)", "the slope factor (Rothermel: ∝ tan²φ) is off", ("line_slope_run",), lambda c: c["line_slope_run"], group="slope"),
    Term("slope_any", "fire", "b · tan²φ", "steep ground of any aspect (rolling material, terrain-channelled wind)", ("line_slope_any",), lambda c: c["line_slope_any"], group="slope"),
    Term("dead_moisture", "fire", "b · 1-h dead fuel moisture", "moisture damping is off", ("moist",), lambda c: c["moist"], group="moisture"),
    Term("humidity", "fire", "b · relative humidity", "humidity recovery is off", ("rh",), lambda c: c["rh"], group="moisture"),
    Term("ember", "fire", "b · Σ canopy(x upwind) e^(−x/L) / Σ e^(−x/L)", "spotting from canopy fuel within L upwind",
         ("ember", "ember_L"), lambda c: _knots(c, "ember", "ember_L"), family=(100.0, 3000.0, True), group="ember", unit="m"),
    Term("building_density", "fire", "b · buildings within 100 m", "fire among houses moves differently than in wildland fuel", ("bld100",), lambda c: c["bld100"], group="houses"),
    Term("gap", "fire", "b · share of houses with a neighbour within d", "house-to-house spread across gaps of d",
         ("gap", "gap_d"), lambda c: _knots(c, "gap", "gap_d"), family=(3.0, 30.0, True), group="houses", unit="m"),
    Term("contrast", "fire", "β · (modelled destroyed share − ½)", "the model over-states (β<0) or under-states its own range of losses", ("mod",), lambda c: c["mod"] - 0.5),
]
# PROTOCOL-FIRE amendment A16, part 2: the overrun. flank and back come from the wind cosine of the A14 tables; late and
# edge_age from the model's own arrival time, on table T2o only (points the model burned).
FIRE += [
    Term("flank_spread", "fire", "b · sin(wind, line from ignition)", "flanking fire: the model's flanks keep spreading where the real flanks went out or were held",
         ("flank",), lambda c: c["flank"], group="flank"),
    Term("backing_spread", "fire", "b · [point is upwind of the ignition]", "backing fire: the model burns back against the wind where the real fire did not",
         ("back",), lambda c: c["back"], group="flank"),
    Term("late_arrival", "fire", "b · (model arrival time / window)", "ground the model reaches late in the window: spread that should have slowed or stopped by then",
         ("late",), lambda c: c["late"], group="late"),
    Term("burn_duration", "fire", "b · hours from model arrival to the end of the window", "how long the modelled edge has been burning; the opposite sign to late arrival",
         ("edge_age",), lambda c: c["edge_age"], group="late"),
]
# PROTOCOL-FIRE amendment A18: a stopping term that needs no crew record. slow[:, j] is 1 where the model's own spread
# rate at the point (from its arrival times on the 300 m lattice) is under slow_v[j] m/min. Table T2o only.
FIRE += [
    Term("slow_edge", "fire", "b · [model spread rate < v]", "a slowly moving edge goes out or is held; the model lets it creep on",
         ("slow", "slow_v"), lambda c: _knots(c, "slow", "slow_v"), family=(0.5, 10.0, True), group="slow", unit="m/min"),
]
# PROTOCOL-FIRE amendment A22: held[:, j] is 1 where the model's head-fire flame length at arrival is under held_v[j] m
# (1.22 and 2.44 m: the 4 ft and 8 ft classes of NWCG PMS 437, direct attack by hand and with equipment). Table T2o.
FIRE += [
    Term("held_edge", "fire", "b · [model flame length < L]", "an edge weak enough to be worked directly is held; the model lets it burn on",
         ("held", "held_v"), lambda c: _knots(c, "held", "held_v"), family=(1.22, 2.44, True), group="held", unit="m"),
]
# PROTOCOL-FIRE amendment A23: dry[:, j] is 1 where there is canopy and the model's largest surface intensity in the
# window exceeds Van Wagner's initiation intensity at foliar moisture dry_m[j] % (Scott and Reinhardt 2001, eq. 11).
FIRE += [
    Term("dry_crown", "fire", "b · [I_surface,max > (CBH (460 + 25.9 m) / 100)^1.5]", "canopy that would light if its foliage were as dry as m (dead needles); the model holds foliage at 100 %",
         ("dry", "dry_m"), lambda c: _knots(c, "dry", "dry_m"), family=(10.0, 100.0, True), group="crown", unit="%"),
]
# PROTOCOL-FIRE amendment A24: heldx[:, j] is held[:, j] where the model reached the point in or after the hour the wind
# event ended (A17's cut on the HRRR box wind, FireSim scripts/wind_event.py), and 0 before it. Table T2o.
FIRE += [
    Term("held_after_event", "fire", "b · [model flame length < L and arrival after the wind event]", "once the wind-driven run is over, an edge weak enough to be worked directly is held; the model lets it burn on",
         ("heldx", "held_v"), lambda c: _knots(c, "heldx", "held_v"), family=(1.22, 2.44, True), group="heldx", unit="m"),
]
# PROTOCOL-FIRE amendment A25: Cruz, Alexander and Wakimoto 2005 (Can. J. For. Res. 35: 1626-1639) crown fire rate.
# crown_ln = ln(CROS / 1 m/min) in canopy cells (0 elsewhere); cac[:, j] = [CAC >= cac_c[j]].
FIRE += [
    Term("cruz_crown", "fire", "b · [canopy] · ln CROS, CROS = 11.02 U10^0.90 CBD^0.19 e^(−0.17 EFFM) (× e^(−CAC) if passive)",
         "where a conifer crown fire would run fast by the Cruz et al. 2005 rate, the model is too slow (b<0) or too fast (b>0)",
         ("crown_ln",), lambda c: c["crown_ln"], group="crownrate"),
    Term("cruz_active", "fire", "b · [CAC ≥ c], CAC = CROS_A · CBD / 3", "ground where Cruz et al. 2005 call the crown fire active",
         ("cac", "cac_c"), lambda c: _knots(c, "cac", "cac_c"), family=(0.5, 2.0, True), group="crownrate"),
]
# PROTOCOL-FIRE amendment A26: crown_c2 = ln CROS (Cruz et al. 2005) with U10 held to 5-32 km/h, EFFM to 7-12 %, CBD to
# 0.12-0.48 inside the rate, CAC from the cell's own CBD, and only in canopy cells whose FBFM40 is a conifer timber model
# (TU1-TU5, TL1, TL3, TL4, TL5, TL7, TL8; Scott and Burgan 2005, RMRS-GTR-153); 0 elsewhere.
FIRE += [
    Term("cruz_conifer_held", "fire", "b · [conifer timber canopy] · ln CROS(U10∈[5,32], EFFM∈[7,12], CBD∈[0.12,0.48])",
         "in conifer timber, where the Cruz et al. 2005 rate held to its fitted range is fast, the model is too slow (b<0) or too fast (b>0)",
         ("crown_c2",), lambda c: c["crown_c2"], group="crownc2"),
]
# PROTOCOL-FIRE amendment A27: ember_xs[:, j] = Σ upwind ln(I / I_n) e^(−x/L_j) / Σ e^(−x/L_j), I the model's fireline
# intensity and I_n the same fuel at the surface rate, in each cell's model arrival hour (0 where it did not crown).
FIRE += [
    Term("ember_rate_excess", "fire", "b · Σ_upwind ln(I / I_n) e^(−x/L) / Σ e^(−x/L)",
         "where crowning cells upwind threw embers by their crown rate rather than the fuel they burned, the model runs too far (b>0)",
         ("ember_xs", "ember_L"), lambda c: _knots(c, "ember_xs", "ember_L"), family=(100.0, 3000.0, True), group="emberx", unit="m"),
]
# PROTOCOL-FIRE amendment A28: ember_mass[:, j] = Σ upwind ln(I_n,E2 / I_n,E1) e^(−x/L_j) / Σ e^(−x/L_j), with I_n,E2 = heat
# per area · R_ref / 60 and I_n,E1 = heat per area · R_surface / 60 (so the log is ln(R_ref / R_surface)), in each cell's
# model arrival hour, 0 under fli_min (FireSim scripts/error_table.py --r-ref).
FIRE += [
    Term("ember_mass_gap", "fire", "b · Σ_upwind ln(I_n,E2 / I_n,E1) e^(−x/L) / Σ e^(−x/L)",
         "where counting embers by fuel mass (E2) would throw more upwind than counting by surface-rate intensity (E1), the model falls short (b<0)",
         ("ember_mass", "ember_L"), lambda c: _knots(c, "ember_mass", "ember_L"), family=(100.0, 3000.0, True), group="embermass", unit="m"),
]
# PROTOCOL-FIRE amendment A29 (compressor only), columns in the model's arrival hour at each point (FireSim
# scripts/error_table.py): t12_c2 = 1 where the C2 rate (A26) set the spread; t12_cbd_lift = 0.19 ln(clip(CBD, 0.12, 0.48) / CBD)
# there (the held CBD in Cruz et al. 2005 eq. 3); t12_night = sun below -0.833 deg (NOAA GML solar position equations);
# t12_u850_ratio = ln(U850 / U10) from HRRR.
FIRE += [
    Term("c2_canopy", "fire", "b · canopy cover · [C2 set the rate]",
         "under closed canopy the C2 crown rate runs too fast (b>0) or too slow (b<0)", ("c2cc",), lambda c: c["c2cc"], group="c2canopy"),
    Term("cbd_lift", "fire", "b · 0.19 ln(clip(CBD, 0.12, 0.48) / CBD) where C2 set the rate",
         "the held CBD floor speeds thin stands beyond what their own CBD gives", ("cbdlift",), lambda c: c["cbdlift"], group="cbdlift"),
    Term("night_aloft", "fire", "b · [night] · ln(U850 / U10)",
         "at night, strong wind aloft that HRRR's 10 m wind does not bring down drives the fire (b<0: model too slow)", ("nightal",), lambda c: c["nightal"], group="nightaloft"),
]
# PROTOCOL-FIRE amendment A31: far reach. ember_far[:, j] = Σ upwind [canopy] e^(−x/L_j) / Σ e^(−x/L_j) and crown_far[:, j] the
# same over cells the model torched (kind >= 2 in their arrival hour), along the window-mean wind, L = 1, 3, 6, 10 km
# (FireSim scripts/error_table.py, EMBER_FAR).
FIRE += [
    Term("ember_far", "fire", "b · Σ_upwind [canopy] e^(−x/L) / Σ e^(−x/L), L in 1-10 km",
         "spotting from canopy kilometres upwind that the model's ember throw does not reach (b<0: model too slow)",
         ("ember_far", "ember_far_L"), lambda c: _knots(c, "ember_far", "ember_far_L"), family=(1000.0, 10000.0, True), group="emberfar", unit="m"),
    Term("crown_far", "fire", "b · Σ_upwind [model torched] e^(−x/L) / Σ e^(−x/L), L in 1-10 km",
         "downwind of kilometres of modelled crowning the record burned and the model did not: its embers do not reach (b<0)",
         ("crown_far", "ember_far_L"), lambda c: _knots(c, "crown_far", "ember_far_L"), family=(1000.0, 10000.0, True), group="crownfar", unit="m"),
]
# PROTOCOL-FIRE amendment A32: beetle-killed lodgepole. USFS Insect and Disease Detection Survey (USDA Forest Service, Forest
# Health Protection and its partners; public domain), mountain pine beetle mortality, dead trees per acre summed from 2000 to
# the fire year at the point (t12_mpb_tpa) and upwind along the window-mean wind with weight e^(-x/L), L = 300, 1000, 3000 m
# (t12_mpb_up; FireSim scripts/add_ads_columns.py). Survey data, not the run: not circular.
FIRE += [
    Term("beetle_here", "fire", "b · ln(1 + ADS dead trees per acre at the point)",
         "where the beetle killed most, the model misses the fire (b<0 in T2: the record burned, the model did not)",
         ("mpbh",), lambda c: c["mpbh"], group="beetlehere"),
    Term("beetle_up", "fire", "b · ln(1 + Σ_upwind ADS dead trees per acre e^(−x/L) / Σ e^(−x/L)), L in 300-3000 m",
         "downwind of beetle-killed stands the model misses the fire (b<0)",
         ("mpb_up", "mpb_L"), lambda c: _knots(c, "mpb_up", "mpb_L"), family=(300.0, 3000.0, True), group="beetleup", unit="m"),
]
# PROTOCOL-FIRE amendment A35: loss given arrival (house survival, S1). Read at houses the model reaches, from FireSim
# scripts/house_table.py: canopy cover in the 3 x 3 cells of 30 m around the house; the model's largest flame length there
# in the hour the house lit; the model's expected effective embers landing in the house's cell in that hour (its own ember
# law and house brands); the distance to the nearest burnable wildland cell. building_density (bld100) is the A14 term.
FIRE += [
    Term("house_canopy", "fire", "b · canopy cover within about 30 m of the house",
         "houses under trees are lost more (b>0) or less than the model says once fire reaches them", ("cc30",), lambda c: c["cc30"], group="housecanopy"),
    Term("house_flame", "fire", "b · ln(model flame length next to the house in the hour it lit)",
         "the model's flame at the wall says more (b>0) or less about loss than its all-or-nothing lighting", ("lnflame",), lambda c: c["lnflame"], group="houseflame"),
    Term("house_embers", "fire", "b · ln(1 + model embers landing at the house in the hour it lit)",
         "ember load at the house sets loss given arrival (b>0: heavier ember fall, more lost)", ("lnember",), lambda c: c["lnember"], group="houseember"),
    Term("wildland_edge", "fire", "b · ln(30 m + distance to the nearest burnable wildland cell)",
         "houses deep inside the built-up area survive (b<0) or are lost differently from those at the wildland edge", ("lnwild",), lambda c: c["lnwild"], group="wildedge"),
]
DOMAINS["fire"] = FIRE

# PROTOCOL-FIRE amendment A43 step 2: the fire's reach through towns. Read per building from FireSim
# scripts/a43_terms_tables.py on the fuels as the model ran them (LANDFIRE FBFM40 after F1). Rothermel systems treat
# urban cells as non-burnable (FBFM 91); Moran et al. 2025 (Int. J. Wildland Fire 34, WF24132) give a burnable urban
# fuel model and Anderson / Albini FM9 (hardwood litter) as its nearest stock match (FireSim firesim/data/urban_fuels.csv,
# sources in docs/sources/fuels/). The distance to the nearest burnable non-urban cell asked for here is the A35 term
# wildland_edge (the same quantity, recomputed and checked equal per building), so it is not added twice.
URBAN_FIRE = [
    Term("urban_path", "fire", "b · share of FBFM 91 cells on the line from the ignition to the house",
         "the more town (non-burnable to the model) lies between the fire's start and a house, the more the model "
         "under-reaches it (b>0: lost more than M5 says); Moran et al. 2025: urban cells treated as non-burnable",
         ("path91",), lambda c: _c(c["path91"]), group="urbanpath"),
    Term("urban_path_u1", "fire", "b · share of FBFM 91 cells with EVT Developed-Low/-Medium/-Open Space on that line",
         "the same, counting only the town cells A43's U1 would burn as FM9 (b>0: M5 misses losses behind burnable town)",
         ("pathU1",), lambda c: _c(c["pathU1"]), group="urbanpath"),
    Term("fm9_crossing", "fire", "b · ln(1 + t₉ / 60 min), t₉ = U1 length on the line / FM9 head rate (12 h mean wind, dead moisture)",
         "hours a burnable-town (FM9) front would need to cross the town between start and house: short crossings that "
         "M5 cannot make at all are where it misses (b<0)", ("t9_min",), lambda c: _c(np.log1p(np.asarray(c["t9_min"], float) / 60.0)),
         group="fm9cross"),
    Term("house_neighbours_any", "fire", "b · share of buildings within 30 m the model lit at all (seed mean)",
         "house-to-house spread once inside the town, untimed (A40 correction): the record's version is untimed too",
         ("nbr_any",), lambda c: _c(c["nbr_any"]), group="house"),
]


# ============================================================================================================ fire spread (A45)
# PROTOCOL-FIRE A45 step 1: readings of a 30 m cell that the model burned and the map did not (over side: y = 1
# over-burned, 0 agreed) or the map burned and the model did not (miss side: y = 1 missed, 0 agreed). Tables: FireSim
# scripts/a45_cell_tables.py. Sources are opened and quoted in FireSim docs/research/A45_size_bias.md unless named here.
SPREAD_A45 = [
    Term("wind_arrival", "fire", "b · ln U₂₀(arrival hour)",
         "the model's own 20-ft wind (HRRR) where and when its fire arrived; b>0: more over-burning where its wind is "
         "strong. Hernandez et al. 2023, IJWF WF22128: high winds led to overestimation; Fovell and Capps 2025: HRRR-era "
         "wind bias +1.42 m/s", ("lnU_arr",), lambda c: _c(c["lnU_arr"]), group="wind"),
    Term("wind_window", "fire", "b · ln mean U₂₀(start to outline time)",
         "the same wind averaged over the window; defined for cells the model never reached", ("lnU_win",),
         lambda c: _c(c["lnU_win"]), group="wind"),
    Term("roughness", "fire", "b · ln z0, z0 = WRF VEGPARM MODIS Z0MAX of the LANDFIRE EVT lifeform",
         "rough ground (forest and town 0.5 m) against smooth (grass 0.12, shrub 0.05 m). Cao and Fovell 2018: roughness is "
         "a principal control of model wind error in Santa Ana winds", ("lnz0",), lambda c: _c(c["lnz0"]), group="rough"),
    Term("wind_x_roughness", "fire", "b · (ln U₂₀(arrival) − mean) · (ln z0 − mean)",
         "strong model wind over rough ground, where Cao and Fovell find the model wind too strong", ("lnU_arr", "lnz0"),
         lambda c: _c(_c(c["lnU_arr"]) * _c(c["lnz0"])), group="windrough"),
    Term("wind_window_x_roughness", "fire", "b · (ln mean U₂₀ − mean) · (ln z0 − mean)", "the same with the window wind",
         ("lnU_win", "lnz0"), lambda c: _c(_c(c["lnU_win"]) * _c(c["lnz0"])), group="windrough"),
    Term("wind_x_developed", "fire", "b · (ln mean U₂₀ − mean) · 1[EVT lifeform Developed]",
         "strong model wind over towns (the developed part of rough ground)", ("lnU_win", "dev"),
         lambda c: _c(_c(c["lnU_win"]) * c["dev"]), group="winddev"),
    Term("canopy_cover", "fire", "b · LANDFIRE canopy cover (fraction)",
         "sheltered midflame wind under canopy (Andrews 2012, GTR-266 eq. 12; in FireSim crown.waf)", ("cc",),
         lambda c: _c(c["cc"]), group="canopy"),
    Term("fuel_grass", "fire", "b · 1[FBFM40 GR or GS]", "grass and grass-shrub cells", ("g_grass",),
         lambda c: _c(c["g_grass"]), group="fuel_grass"),
    Term("fuel_shrub", "fire", "b · 1[FBFM40 SH]", "shrub (chaparral) cells", ("g_shrub",), lambda c: _c(c["g_shrub"]), group="fuel_shrub"),
    Term("fuel_timber", "fire", "b · 1[FBFM40 TU or TL]",
         "timber understory and litter. Hernandez et al. 2023: timber 'strong underprediction'; Cruz and Alexander 2013: "
         "under-prediction in 75 % of 49 datasets", ("g_timber",), lambda c: _c(c["g_timber"]), group="fuel_timber"),
    Term("fuel_slash", "fire", "b · 1[FBFM40 SB]", "slash and blowdown cells", ("g_slash",), lambda c: _c(c["g_slash"]), group="fuel_slash"),
    Term("fuel_urban", "fire", "b · 1[FBFM40 91]", "town cells the model cannot burn (Moran et al. 2025, IJWF WF24132)",
         ("g_urban",), lambda c: _c(c["g_urban"]), group="fuel_urban"),
    Term("slope", "fire", "b · tan(slope)", "upslope spread (Rothermel 1972 slope factor 5.275 β^-0.3 tan²θ)", ("tan",),
         lambda c: _c(c["tan"]), group="slope"),
    Term("spot_origin", "fire", "b · 1[the cell's steepest-descent root on the seed's arrival grid was lit > 1 min after the start]",
         "the model's fire reached the cell from a spot or ember ignition, not by continuous spread from the start", ("spot",),
         lambda c: _c(c["spot"]), group="spot"),
    Term("rh_arrival", "fire", "b · RH (%) at the arrival hour (stations, inverse distance, as the model reads them)",
         "dry air when the model's fire arrived (dead fuel moisture follows RH)", ("rh_arr",), lambda c: _c(c["rh_arr"]), group="rh"),
    Term("rh_window", "fire", "b · mean RH (%) over the window", "the same, averaged over the window", ("rh_win",),
         lambda c: _c(c["rh_win"]), group="rh"),
    Term("diurnal", "fire", "b · cos(2π (h_local − 15) / 24), h_local = UTC hour + lon / 15",
         "afternoon arrival (+1 at 3 pm) against night arrival (−1 at 3 am)", ("diurnal",), lambda c: _c(c["diurnal"]), group="diurnal"),
    Term("ign_distance", "fire", "b · ln(1 + distance from the ignition / 1 km)",
         "error that grows along the run (ERF-LSFIRE 2026 preprint: started from an observed perimeter, final-area bias within -6 %)",
         ("lndist",), lambda c: _c(c["lndist"]), group="distance"),
]


# ============================================================================================================ town fire (A46)
# PROTOCOL-FIRE A46: house-to-house spread once the fire is in town. Readings per building (population B, pre-fire
# outlines of A40) from FireSim scripts/a46_tables.py; every neighbour reading uses the MODEL's lit houses (seed share
# p_j), never the record. Sources opened in the research note (project files wildfire/urban_research/r1-r3).
URBAN_A46 = [
    Term("gap_regime_close", "fire", "b · 1[edge gap to nearest building < 4.3 m]",
         "conflagration spacing: IBHS 2025 LA fires early insights, conflagration at 8 to 14 ft", ("gap_close",),
         lambda c: _c(c["gap_close"]), group="gapregime"),
    Term("gap_regime_far", "fire", "b · 1[edge gap to nearest building > 9 m]",
         "isolated-ignition spacing: IBHS 2025, discrete ignitions at 30 to 70 ft", ("gap_far",),
         lambda c: _c(c["gap_far"]), group="gapregime"),
    Term("density_100", "fire", "b · ln(1 + buildings per ha within 100 m)",
         "dense blocks burn as one (Syphard, Brennan and Keeley 2014, IJWF WF13158; Kenny 2026 via news release only)",
         ("dens100",), lambda c: _c(np.log1p(c["dens100"])), group="density"),
    Term("nbr_lit_18", "fire", "b · ln(1 + Σ p_j, buildings j within 18 m)",
         "model-lit neighbours inside Knapp et al. 2021's 18 m survival break (Fire Ecology 17:25)", ("nlit18",),
         lambda c: _c(np.log1p(c["nlit18"])), group="nbrlit"),
    Term("nbr_lit_100", "fire", "b · ln(1 + Σ p_j, buildings j within 100 m)",
         "model-lit buildings within 100 m, Knapp 2021's strongest negative survival predictor", ("nlit100",),
         lambda c: _c(np.log1p(c["nlit100"])), group="nbrlit"),
    Term("rad_dose", "fire", "b · ln(1 + Σ_j p_j 0.35·10 MW/(4π R_ij²) / 1 kW m⁻²), R ≥ 3 m, R < 100 m",
         "radiant load from model-lit buildings, point-source form of Purnomo et al. 2024 (IJWF WF24102)", ("raddose",),
         lambda c: _c(np.log1p(c["raddose"])), group="raddose"),
    Term("rad_dose_wood", "fire", "b · 1[(q − 10)^1.6 · 3600 s ≥ 6390], q = rad_dose flux (kW m⁻²)",
         "an hour of that flux reaches the timber heat dose (Cicione et al. 2021, Fire Technology 57)", ("raddose_wood",),
         lambda c: _c(c["raddose_wood"]), group="raddose"),
    Term("hamada_bridge", "fire", "b · 1[gap to nearest model-lit building < 1.15(5 + 0.5 v)], v = its arrival-hour 20-ft wind",
         "flame and heat can bridge the gap in this wind (Hamada 1951 via Research Square rs-3801162)", ("hamada",),
         lambda c: _c(c["hamada"]), group="hamada"),
    Term("downwind_lit", "fire", "b · Σ p_j cos θ_ij / R_ij² ÷ Σ p_j / R_ij² (0 if none)",
         "lit neighbours sit upwind of the house (SWUIFT 2021 downwind gate, Masoudvaziri et al.)", ("downwind",),
         lambda c: _c(c["downwind"]), group="downwind"),
    Term("house_embers", "fire", "b · ln(1 + Σ p_j 306.77 e^(0.1879 v_j) A_roof,j LN(x_ij; ln 30v_j, 0.3) N(y_ij; 0, 4.85 m))",
         "embers thrown by burning houses landing at this house (SWUIFT 2021 generation and landing)", ("embers46",),
         lambda c: _c(np.log1p(c["embers46"])), group="houseembers"),
    Term("ember_pile_crit", "fire", "b · ln ψ_crit, ψ_crit = 0.211/((v + 0.073)(4.111 − v)) g cm⁻², v midflame ∈ [0.1, 4]",
         "ember mass needed to light material at the house's local wind (De Beer et al. 2023 via ELMFIRE tech reference)",
         ("psicrit",), lambda c: _c(np.log(c["psicrit"])), group="emberpile"),
    Term("shelter", "fire", "b · ln S, S = U(2 m)/U(10 m open): Macdonald zd, z0 from λp, λf; log law from 60 m; Belcher decay",
         "slower wind among buildings (Macdonald 1998 via Grimmond and Oke 1999; Belcher, Jerram and Hunt 2003; caveat Castro 2017)",
         ("lnS",), lambda c: _c(c["lnS"]), group="shelter"),
    Term("lee_cavity", "fire", "b · 1[in the lee cavity of an upwind building], L_r = 1.8 W/((L/H)^0.3 (1 + 0.24 L/H))",
         "sheltered ember-trap zone behind buildings (QUIC-URB form via Bernard et al. 2023)", ("leecav",),
         lambda c: _c(c["leecav"]), group="leecav"),
    Term("canopy_ring", "fire", "b · mean canopy cover 30 to 100 m from the house",
         "the vegetation ring that mattered in the Camp Fire (Knapp 2021; 0 to 30 m did not)", ("cc_ring",),
         lambda c: _c(c["cc_ring"]), group="canopyring"),
]

# California pass (DINS fires): features as recorded; Unknown is its own indicator, never filled (outcome-dependent).
def _feat(name, key, meaning, src):
    return [Term(name, "fire", f"b · 1[{key} as recorded]", f"{meaning} ({src})", (key,), lambda c, k=key: _c(c[k]), group=name),
            Term(name + "_unknown", "fire", f"b · 1[{key} recorded Unknown]", "missing feature (missingness depends on the outcome)",
                 (key + "_unk",), lambda c, k=key + "_unk": _c(c[k]), group=name)]


CA_A46 = (_feat("roof_wood", "roof_wood", "wood roof, odds +539 %", "Troy et al. 2022, IJWF 31")
          + _feat("vent_unscreened", "vent_unscr", "unscreened vents; no vents -74 to -77 %", "Troy 2022")
          + _feat("window_single", "win_single", "single-pane windows; multi-pane -23 to -49 %", "Troy 2022")
          + _feat("deck_wood", "deck_wood", "wood deck on grade or elevated; at-grade wood +141 %", "Troy 2022")
          + _feat("fence_combustible", "fence_comb", "combustible attached fence, +64 %", "Troy 2022")
          + _feat("eaves_unenclosed", "eaves_unenc", "unenclosed eaves; enclosed RR 0.79", "Syphard and Keeley 2019, Fire 2(3):49")
          + _feat("built_2008_on", "built08", "Chapter 7A era; built after 2007 -63 %", "Troy 2022; Knapp 2021"))


# PROTOCOL-FIRE A48: pre-fire greenness (FireSim scripts/a47_green.py, Landsat 8/9 OLI C2 L2) per A45 cell and per A46
# house (mean over valid cells 30 to 100 m away). Missing readings are filled and marked by g_none (its own term).
def _green(prefix, where):
    p = prefix
    return [
        Term(p + "ndmi_anom", "fire", "b · (NDMI − 5-year median NDMI, same 16-day window)" + where,
             "canopy water against the place's own normal; b>0 on the over side: wetter-than-normal ground over-burned (M5 "
             "treats every herb as cured). NDMI per USGS; anomaly form as Costa-Saura 2021's mean-NDMI term",
             (p + "ndmi_anom",), lambda c, k=p + "ndmi_anom": _c(c[k]), group="g_ndmi"),
        Term(p + "ndvi_anom", "fire", "b · (NDVI − 5-year median NDVI, same window)" + where,
             "greenness against the place's own normal", (p + "ndvi_anom",), lambda c, k=p + "ndvi_anom": _c(c[k]), group="g_ndvi"),
        Term(p + "curing", "fire", "b · clip(1 − (NDVI − 0.2)/(NDVI_peak5y − 0.2), 0, 1)" + where,
             "herbaceous curing, CWFIS form (Canadian Wildland Fire Information System), peak = 5-year all-month p95 NDVI",
             (p + "curing",), lambda c, k=p + "curing": _c(c[k]), group="g_cure"),
        Term(p + "rg", "fire", "b · (NDVI − min)/(max − min) over the five prior windows" + where,
             "relative greenness (USGS Wildland Fire Potential Index)", (p + "rg",), lambda c, k=p + "rg": _c(c[k]), group="g_rg"),
        Term(p + "dline_global", "fire", "b · 1[curing ≥ 0.20] on every vegetated cell" + where,
             "one global danger line: the CSIRO grassland curing function gives no spread below 20 % curing (Cruz et al. 2015)",
             (p + "dline_global",), lambda c, k=p + "dline_global": _c(c[k]), group="g_line"),
        Term(p + "dline_type", "fire", "b · 1[curing ≥ 0.20] on FBFM40 GR/GS cells only, 0 on shrub and timber" + where,
             "the per-type line as far as published values reach: grass 20 % curing (Cruz 2015); the chamise line (LFM ≤ 79 %, "
             "Dennison and Moritz 2009) waits for a live-fuel-moisture reading (LF2)", (p + "dline_type",),
             lambda c, k=p + "dline_type": _c(c[k]), group="g_line"),
        Term("g_none", "fire", "b · 1[no valid greenness reading]" + where,
             "town, water, snow, cloud gap or never green: the label of a filled reading", ("g_none",), lambda c: _c(c["g_none"]), group="g_none"),
    ]


GREEN_A48_CELL = _green("", " (the cell's own 30 m reading)")
GREEN_A48_HOUSE = _green("ring_", " (mean over valid cells 30 to 100 m from the house)")


# PROTOCOL-FIRE A50: batch screen of missing variables (FireSim scripts/a50_screen_tables.py). Each b · reading, centred.
def _t(name, formula, meaning, key=None):
    k = key or name
    return Term(name, "fire", formula, meaning, (k,), lambda c, k=k: _c(c[k]), group="s_" + name)


_A50_COMMON = [
    _t("gust_factor", "b · mean(HRRR 10 m gust / 10 m speed) over the window",
       "gustiness the model leaves out (M5 runs with gust share 0); HRRR gust is a model diagnostic"),
    _t("wind_bias", "b · mean ln(U20 HRRR / U20 stations, inverse-distance)",
       "where the model's wind runs above the measured wind (Fovell and Capps 2025: HRRR-era bias +1.42 m/s)"),
    _t("aspect_sw", "b · cos(aspect − 225°) · sin(slope)",
       "south-west facing, steeper slopes (Beers, Dress and Wensel 1966 aspect transform): drier fuel M5 does not see"),
    _t("road_dist", "b · ln(1 + d_road / 100 m)", "distance to LANDFIRE's thin non-burnable lines (roads, FireSim rule R1)"),
]
SCREEN_A50_CELL = _A50_COMMON + [
    _t("sun_inc", "b · max(0, cos incidence of the sun on the slope at the arrival minute)",
       "sunlit against shaded or night arrival (NOAA solar position): fuel heated by the sun"),
    _t("burned_10y", "b · 1[MTBS perimeter within 10 years before ignition]", "recent burn scar (MTBS)"),
    _t("treated_10y", "b · 1[USFS hazardous-fuels treatment completed within 10 years before ignition]", "recent fuel treatment (USFS FACTS)"),
]
SCREEN_A50_HOUSE = _A50_COMMON + [
    _t("veg15", "b · share of burnable fuel within 15 m of the footprint edge",
       "vegetation touching the house (A49 TG1's exposure; NFPA / IBHS 0 to 5 ft and 5 to 30 ft zones)"),
    _t("cc15", "b · mean canopy cover within 15 m of the footprint edge", "tree canopy at the house"),
    _t("ln_area", "b · ln footprint area", "building size"),
    _t("nonres", "b · 1[USA Structures occupancy not Residential]", "commercial, industrial, public and other non-home buildings"),
    _t("occ_none", "b · 1[no USA Structures match within 10 m]", "label of a missing occupancy"),
]


# PROTOCOL-FIRE A52 step 0: reference-outline quality and the growth-rate term (physics/fire_a52.py). y = ln(model area /
# mapped area) per outline; fire offsets always in. These name faults in the reference, not physics the model lacks,
# except ln_hours, which names a growth-rate error (A36's untested lead).
REF_A52 = [
    _t("dup_stamp", "b · 1[another outline within 0.05 h of this one's time stamp differs in area by > 10 %]",
       "the time field is an edit or publish time, not when the shape was mapped (NIFC ODA PolygonDateTime, copied by WFIGS)"),
    _t("non_mono", "b · 1[area more than 10 % below an earlier-stamped outline of the same fire]",
       "a burned area cannot shrink: one of the two outlines is mis-timed or incomplete"),
    _t("ln_hours", "b · ln(hours since ignition)",
       "growth-rate error: b > 0 = the model starts too small and ends too big (A36's named, untested lead)"),
]


# PROTOCOL-FIRE A54 read 3b: yard trees from USFS Tree Canopy Cover (Science, the year before each fire) on town
# (FBFM 91) cells around each house (FireSim scripts/a54_tcc.py). TCC_A54_HOUSE alone; TCC_CC_A54_HOUSE adds A50's cc15
# (LANDFIRE canopy cover within 15 m) beside it.
TCC_A54_HOUSE = [
    _t("tcc15", "b · mean TCC (fraction) over town cells 0-15 m from the footprint edge", "yard trees touching the house"),
    _t("tcc30", "b · mean TCC over town cells 15-30 m from the footprint edge", "yard trees in the next ring"),
    _t("tcc100", "b · mean TCC over town cells 30-100 m from the house", "neighbourhood trees (canopy_ring's annulus, town cells)"),
    _t("tcc_none", "b · 1[a ring with no town cell or no TCC value]", "label of a missing TCC reading"),
]
TCC_CC_A54_HOUSE = TCC_A54_HOUSE + [_t("cc15", "b · mean LANDFIRE canopy cover within 15 m of the footprint edge", "A50's canopy reading, beside TCC")]

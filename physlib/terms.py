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


# ------------------------------------------------------------------------------------------- flood at real marks
# Protocol 11 (flood wall check). Residual r = model minus mark (m) at USGS high-water marks, rule D's error. Context
# comes from the run and its inputs only (CHI tools/gate2/walls_terms.py), never from other marks.
FLOOD_WALL = [
    Term("volume_scale", "flood", "b · h", "the miss grows with the model's depth: too much or too little water (rain "
         "total, losses) or a roughness that scales every depth", ("h_model",), lambda c: c["h_model"]),
    Term("depth_power", "flood", "b · ln(h + 0.1)", "shallow and deep water are off by different factors (a depth-"
         "dependent roughness or infiltration error)", ("h_model",), lambda c: np.log(c["h_model"] + 0.1)),
    Term("floodplain_height", "flood", "b · HAND", "the miss grows with height above the local low: the channel carries "
         "too little (missing bathymetry under lidar water) or too much", ("hand",), lambda c: c["hand"], group="valley"),
    Term("channel_distance", "flood", "b · ln(1 + d_ch / 10 m)", "the miss changes away from the main flow path "
         "(overbank exchange, floodplain storage)", ("d_channel",), lambda c: np.log1p(c["d_channel"] / 10.0), group="valley"),
    Term("edge_loss", "flood", "b · exp(−d_edge / L)", "water leaves or piles up at the model's edge within L of it "
         "(boundary condition, box too small)", ("d_edge",), lambda c: (lambda L: np.exp(-c["d_edge"] / L)),
         family=(30.0, 600.0, True), unit="m"),
    Term("blockage", "flood", "b · building share within 30 m", "dense buildings raise or lower water more than the "
         "model's walls do (conveyance, storage lost)", ("bld_frac",), lambda c: c["bld_frac"]),
    Term("ground_slope", "flood", "b · S", "the miss tracks ground slope (steep, fast flow: friction or timing)",
         ("slope",), lambda c: c["slope"]),
    Term("velocity_head_wall", "flood", "b · V² / 2g", "marks on upstream faces record run-up the model's level omits",
         ("V",), lambda c: c["V"] ** 2 / (2 * G0)),
    Term("datum_kind", "flood", "b · [height-above-ground mark]", "marks read as height above ground and marks with a "
         "NAVD88 level disagree: a datum or ground-reading error", ("kind_hag",), lambda c: c["kind_hag"]),
    Term("on_building", "flood", "b · [mark on a building]", "marks on walls differ from open-ground marks (wall "
         "treatment, local run-up or shelter)", ("at_building",), lambda c: c["at_building"]),
    # protocol 15 (27 Nov 2026): after the thin-film fix, the Lumber marks still read ~0.6 m low
    Term("storage_fill", "flood", "b · d_ch / (d_ch + L)", "the floodplain far from the river has not filled to the "
         "river's level when the run stops (a steady run cut short, or too little volume reaching the swamp)",
         ("d_channel",), lambda c: (lambda L: c["d_channel"] / (c["d_channel"] + L)), family=(30.0, 1000.0, True), unit="m",
         group="valley"),
    Term("spill_rise", "flood", "b · (spill − ground)", "water must climb over a ridge (road, railway, levee) to reach "
         "the mark; the real flood got through culverts the model does not have", ("spill_rise",),
         lambda c: c["spill_rise"]),
    Term("town_offset", "flood", "per-town offset", "a whole town is off by one amount (its rain product or inflow)",
         ("site_onehot",), lambda c: c["site_onehot"], group="offset", physics=False),
]

# Protocol 11, buildings: target = the model's depth at an observed-dry building's wall (should be 0). CHI
# tools/gate2/walls_bld.py writes the context.
FLOOD_WALL_BLD = [
    Term("contributing_area", "flood", "b · ln(1 + A / 100 m²)", "uphill runoff piles against the walls: the model's "
         "walls block flow the real ground lets past (gaps, yards, drains)", ("contrib",), lambda c: np.log1p(c["contrib"] / 100.0)),
    Term("roof_drop", "flood", "b · footprint / ring area", "too much roof rain lands at the walls (FloodSim spreads "
         "each roof's rain over the cells touching it)", ("roof_drop",), lambda c: c["roof_drop"]),
    Term("bld_slope", "flood", "b · S", "water banks against walls on steep ground", ("slope",), lambda c: c["slope"]),
    Term("bld_hand", "flood", "b · HAND", "houses high above the stream get wet (rain on the ground, not the river)",
         ("hand",), lambda c: c["hand"]),
    Term("bld_edge", "flood", "b · exp(−d_edge / L)", "water piles up or leaves near the model's edge", ("d_edge",),
         lambda c: (lambda L: np.exp(-c["d_edge"] / L)), family=(30.0, 600.0, True), unit="m"),
    Term("bld_footprint", "flood", "b · ln(footprint / 100 m²)", "big buildings collect more water (their own size)",
         ("footprint",), lambda c: np.log(np.maximum(c["footprint"], 1.0) / 100.0)),
]


# ------------------------------------------------------------------------------------------- depth (protocol 12)
# Planted FloodSim depth cases (FloodSim benchmarks/physics/depth). Target y = ln(h_model / h_true).
FLOOD_DEPTH = [
    Term("raster_width", "flood", "−0.6 · ln(Wm / W)", "the channel the model sees is wider or narrower than the real one "
         "(cells snap to the footprint); depth ∝ width^−0.6 at a given flow", ("Wm", "W"),
         lambda c: -0.6 * np.log(c["Wm"] / c["W"]), fixed=True),
    Term("wall_friction", "flood", "b · ln(1 + 2h/W)", "walls drag on the flow and the 2D model has bed friction only "
         "(expected b ≈ −0.4)", ("h", "W"), lambda c: np.log1p(2 * c["h"] / c["W"])),
    Term("cells_across", "flood", "b · dx / Wm", "too few cells across the channel to carry the flow", ("Wm", "dx"),
         lambda c: c["dx"] / c["Wm"]),
    Term("edge_drawdown", "flood", "b · exp(−x_e / (λ·Lb))", "a free edge drains the river within λ backwater lengths",
         ("x_e", "Lb"), lambda c: (lambda lam: np.exp(-c["x_e"] / (lam * c["Lb"]))), family=(0.05, 2.0, True)),
    Term("froude", "flood", "b · Fr", "the miss grows with flow speed", ("Fr",), lambda c: c["Fr"]),
    Term("sheet_scale", "flood", "b · ln x", "sheet-flow depth grows along the slope with the wrong power", ("x",),
         lambda c: np.log(c["x"])),
    Term("slope_term", "flood", "b · ln S", "the miss tracks slope", ("S",), lambda c: np.log(c["S"])),
    Term("cell_size", "flood", "b · ln dx", "the miss tracks cell size", ("dx",), lambda c: np.log(c["dx"])),
    Term("roughness", "flood", "b · ln n", "the miss tracks roughness", ("n",), lambda c: np.log(c["n"])),
]



# ------------------------------------------------------------------------------------- river edge (flood rounds 2-3)
# Terms for the downstream-edge problem (CHI FLOOD-WALLS-2/3; research brief library 03, 30 Nov 2026). Residual
# r = model minus mark (m), as FLOOD_WALL. Lb = 0.7 D / S (Samuels 1989 backwater length, D bankfull depth, S slope).
# x_up is the distance along the river from the box's downstream edge up to the mark. Context keys are optional:
# a term is skipped when its inputs are missing.
FLOOD_EDGE = [
    Term("edge_backwater", "flood", "Δη_e · exp(−x_up / (λ·Lb))", "the edge level is wrong by Δη_e (edge rule minus the "
         "gauge) and the error decays upstream over backwater lengths; coefficient 1 means the edge is the whole story",
         ("edge_err", "x_up", "Lb"), lambda c: (lambda lam: c["edge_err"] * np.exp(-c["x_up"] / (lam * c["Lb"]))),
         family=(0.1, 5.0, True), fixed=True, group="edge"),
    Term("edge_reach", "flood", "b · exp(−x_up / Lb)", "marks within a backwater length of the edge miss together (edge "
         "error of unknown size)", ("x_up", "Lb"), lambda c: np.exp(-c["x_up"] / c["Lb"]), group="edge"),
    Term("conveyance_deficit", "flood", "b · ln(1 + A_bf / A_dem)", "the lidar sees the water surface, not the bed: the "
         "channel below it (bankfull area A_bf from hydraulic geometry) is missing from the model's section A_dem",
         ("A_bf", "A_dem"), lambda c: np.log1p(c["A_bf"] / c["A_dem"])),
    Term("downstream_control", "flood", "b · exp(−x_c / Lb)", "a bridge, dam, weir or confluence x_c below the mark sets "
         "the level; normal depth on the slope is the wrong law there", ("x_ctrl", "Lb"),
         lambda c: np.exp(-c["x_ctrl"] / c["Lb"])),
    Term("confluence_share", "flood", "b · Q_trib / (Q_trib + Q_main)", "a tributary or main stem below holds the river "
         "up (backwater from the other branch)", ("q_trib", "q_main"), lambda c: c["q_trib"] / (c["q_trib"] + c["q_main"])),
    Term("loop_rating", "flood", "b · dh/dt at peak", "rising and falling limbs carry different flow at one stage "
         "(hysteresis); a single rating curve misses fast floods", ("dhdt",), lambda c: c["dhdt"]),
    Term("rating_extrapolation", "flood", "b · ln max(1, Q / Q_meas,max)", "the peak is above the gauge's highest "
         "measured flow, so the rating is extrapolated", ("q", "q_meas_max"),
         lambda c: np.log(np.maximum(1.0, c["q"] / c["q_meas_max"]))),
    Term("vertical_datum", "flood", "b · [gauge on NGVD29]", "an NGVD29 gauge converted to NAVD88 carries a datum error",
         ("ngvd29",), lambda c: np.asarray(c["ngvd29"], np.float64)),
    Term("tide_phase", "flood", "b · cos(2π (t_peak − t_HW) / 12.42 h)", "a tidal edge: the river peak meets high or low "
         "water (M2 period)", ("t_lag_h",), lambda c: np.cos(2 * np.pi * np.asarray(c["t_lag_h"]) / 12.42)),
]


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

# Near-wall LBM failure modes from the literature (PROTOCOL-20 part W). ctx: n = unit vector to the nearest solid
# cell in the flow frame (wind +x), w = e^(-wall_cells/4); side_wall = w|n_y|, lee_wall = w max(0,-n_x), front_wall = w max(0,n_x).
WIND_WALL = [
    Term("side_wall", "wind", "b · e^(−wall_cells/4) · |n_y|", "the nearest wall runs along the flow: bounce-back misses "
         "its shear drag on a coarse grid (Han, Ooka & Kikumoto 2020), so flow beside it runs too fast", ("side_wall",),
         lambda c: c["side_wall"]),
    Term("lee_wall", "wind", "b · e^(−wall_cells/4) · max(0, −n_x)", "the nearest wall is upwind: the point sits in its "
         "lee, where too little mixing leaves the wake too slow (Yoshie 2007 via Blocken 2018; SimScale AIJ D)",
         ("lee_wall",), lambda c: c["lee_wall"]),
    Term("front_wall", "wind", "b · e^(−wall_cells/4) · max(0, n_x)", "the nearest wall is downwind (windward face)",
         ("front_wall",), lambda c: c["front_wall"]),
]


# Roof shear layer over a cross-flow canyon (Protocol 38C loop, 10 Dec 2026; physics/sweep38/wind_roof.py). ctx: x_le = distance
# downstream of the lee face of the block upwind, in H (0..W/H inside the canyon); z_rel = (z - H)/H; eta = z_rel / max(x_le, 0.05)
# is the shear-layer coordinate (a layer that starts at the roof edge and thickens downstream is a band of |eta|).
WIND_ROOF = [
    Term("shear_band", "wind", "b · e^(−(eta/0.2)²)", "the point sits inside the shear layer shed from the upwind roof edge: an eddy "
         "viscosity that stays on in pure shear (Smagorinsky) thickens it, so roof level runs too slow and the canyon below too fast",
         ("eta",), lambda c: np.exp(-(np.asarray(c["eta"], np.float64) / 0.2) ** 2)),
    Term("below_roof", "wind", "b · max(0, −z_rel) · 4 x_le (1 − x_le)", "inside the canyon, strongest mid-canyon: momentum mixed down "
         "through the roof layer spins the canyon vortex core too fast", ("z_rel", "x_le"),
         lambda c: np.maximum(0, -np.asarray(c["z_rel"], np.float64)) * 4 * np.clip(c["x_le"], 0, 1) * (1 - np.clip(c["x_le"], 0, 1))),
    Term("canyon_mid", "wind", "b · 4 x_le (1 − x_le)", "pedestrian plane inside a cross-flow canyon: too fast mid-canyon, too slow "
         "beside the two walls (vortex too close to solid-body rotation)", ("x_le",),
         lambda c: 4 * np.clip(c["x_le"], 0, 1) * (1 - np.clip(c["x_le"], 0, 1))),
]


# PROTOCOL-21 (1 Dec 2026): heat x wind. Street-to-street air temperature departures (observed minus model, each
# from the network's hourly median) against one 10 m wind per city-hour. Wind can only act through wind x site terms.
# ctx: md (model departure, K), md_calm (md / U10), md_lnU (md ln U10), ex_calm (model urban excess departure / U10),
# down (sensor position along the wind from the network centre, km), down_calm (down / U10), md_night, md_cos, md_sin.
def _ht(n, f, m, physics=True):
    return Term(n, "heat-wind", f, m, (n,), lambda c, n=n: c[n], physics=physics)


HEAT_WIND = [
    _ht("md", "b · ΔT_model", "the model's street-to-street contrast is too weak or too strong overall (control)", False),
    _ht("md_night", "b · ΔT_model · [night]", "contrast wrong at night only (control, not wind)", False),
    _ht("md_cos", "b · ΔT_model · cos(2πh/24)", "contrast wrong with time of day (control, not wind)", False),
    _ht("md_sin", "b · ΔT_model · sin(2πh/24)", "contrast wrong with time of day (control, not wind)", False),
    _ht("md_calm", "b · ΔT_model / U10", "real streets pull apart more in calm air than modelled: ventilation too strong or too uniform"),
    _ht("md_lnU", "b · ΔT_model · ln U10", "contrast should shrink with wind faster or slower than modelled (log law)"),
    _ht("ex_calm", "b · (T_model − T_open)_dep / U10", "the urban excess should grow more in calm air (street ventilation)"),
    _ht("down", "b · s_down", "sensors downwind of the network centre are warmer or cooler than modelled (plume, any wind)"),
    _ht("down_calm", "b · s_down / U10", "the downwind plume is stronger or weaker than the model's transport carries"),
]

DOMAINS = {"wind": WIND, "heat": HEAT, "flood": FLOOD, "flood_wall": FLOOD_WALL, "flood_wall_bld": FLOOD_WALL_BLD, "flood_depth": FLOOD_DEPTH, "ground": GROUND, "ground_rate": GROUND_RATE, "wind_wall": WIND_WALL, "heat_wind": HEAT_WIND}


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
DOMAINS.update({"wind_roof": WIND_ROOF, "wind_full": WIND_FULL, "heat_full": HEAT + HEAT_V2})

# ============================================================================================================ nwp
# Errors of a learned (or any gridded) weather model, r = (forecast − analysis) / spread for one variable at one point
# and lead. Inputs are known at the start or fixed: lat, land (0-1), height_km, sun (cos zenith at valid time),
# msl_anom (hPa, from the zonal mean), msl_curv (hPa per cell², discrete Laplacian), spin850 (1e-5 s⁻¹),
# wind850 (m/s), q850 (g/kg), tend (the variable's last 6 h change). Added 24 Nov 2026 for WindSim Part F.
OMEGA = 7.2921e-5
NWP = [
    Term("diffusion", "nwp", "κ · ∇²x₀", "the model smooths highs and lows like extra diffusion (κ>0 fills lows, flattens highs)",
         ("msl_curv",), lambda c: c["msl_curv"], group="smoothing"),
    Term("vortex_spin_down", "nwp", "b · ζ₈₅₀ · max(0, U₈₅₀ − U₀)", "strong, windy vortices (storms) are spun down",
         ("spin850", "wind850"), lambda c: (lambda u0: c["spin850"] * np.maximum(c["wind850"] - u0, 0.0)),
         family=(0.0, 15.0, False), group="vortex", unit="m/s"),
    Term("vortex_abs", "nwp", "b · |ζ₈₅₀|", "errors grow with spin of either sign (cyclones and anticyclones)", ("spin850",),
         lambda c: np.abs(c["spin850"]), group="vortex"),
    Term("coriolis", "nwp", "b · f,  f = 2Ω sin φ", "wind-pressure balance is off by latitude", ("lat",),
         lambda c: 2 * OMEGA * np.sin(np.radians(c["lat"])) * 1e4, group="latitude"),
    Term("polar", "nwp", "b · max(0, |φ| − 60°)", "the lat-lon grid converges near the poles", ("lat",),
         lambda c: np.maximum(np.abs(c["lat"]) - 60.0, 0.0), group="latitude"),
    Term("terrain_reduction", "nwp", "b · [land] · z_s · p′", "sea-level pressure reduced over high ground is off", ("land", "height_km", "msl_anom"),
         lambda c: c["land"] * c["height_km"] * c["msl_anom"], group="land"),
    Term("land_anomaly", "nwp", "b · [land] · p′", "highs and lows behave differently over land", ("land", "msl_anom"),
         lambda c: c["land"] * c["msl_anom"], group="land"),
    Term("extrapolation", "nwp", "b · Δx₋₆ₕ", "the model carries the last change on too far (b>0) or too little (b<0)", ("tend",),
         lambda c: c["tend"]),
    Term("diurnal", "nwp", "b · cos Z⁺", "daytime heating is out of phase or too strong", ("sun",), lambda c: c["sun"]),
    Term("latent_heating", "nwp", "b · q₈₅₀ · max(ζ₈₅₀ · sign φ, 0)", "moist cyclones deepen from latent heat the model lacks",
         ("q850", "spin850", "lat"), lambda c: c["q850"] * np.maximum(c["spin850"] * np.sign(c["lat"] + 1e-9), 0.0)),
]
DOMAINS.update({"nwp": NWP})

# ============================================================================================================ track
# Errors of a hurricane track forecast at one lead, split along and across the storm's real path: r = error · axis (km,
# along > 0 = forecast too fast, cross > 0 = forecast right of the real path), scaled by its spread. Inputs: lat (°),
# r34 (mean 34 kt wind radius, nm, floored at 50), vmax (kt), nw (the north-west unit vector projected on the target
# axis: the direction beta drift pushes a northern-hemisphere vortex), speed (start motion, km/h), u200 and shr (start
# environment, m/s, from our own model), deficit (model's central pressure minus the real one at 6 h, hPa), land (share
# of the real path over land), and two hindsight inputs flagged as such: turn (signed change of heading over the
# forecast, degrees, right > 0) and accel (real speed late / early − 1). Added 28 Nov 2026 for WindSim hurricane Test 2.
BETA0 = 2 * OMEGA / 6.371e6
TRACK = [
    Term("beta_drift", "track", "b · (β/β₀) · R₃₄ · (n̂w · ê),  β = 2Ω cos φ / a", "the model misses the vortex's own north-west drift from Earth's curvature (beta effect), more for big storms",
         ("lat", "r34", "nw"), lambda c: np.cos(np.radians(c["lat"])) * c["r34"] / 100 * c["nw"], group="beta"),
    Term("beta_drift_strength", "track", "b · (β/β₀) · V_max · (n̂w · ê)", "the missed beta drift scales with storm strength",
         ("lat", "vmax", "nw"), lambda c: np.cos(np.radians(c["lat"])) * c["vmax"] / 100 * c["nw"], group="beta"),
    Term("coriolis_f", "track", "b · f,  f = 2Ω sin φ", "errors change with latitude through Earth's spin", ("lat",),
         lambda c: 2 * OMEGA * np.sin(np.radians(c["lat"])) * 1e4, group="latitude"),
    Term("poleward", "track", "b · max(0, φ − 25°)", "north of the subtropical ridge (westerlies, transition) the model goes wrong", ("lat",),
         lambda c: np.maximum(c["lat"] - 25.0, 0.0) / 10, group="latitude"),
    Term("start_speed", "track", "b · |c₀|", "fast-moving storms are forecast too slow or too fast", ("speed",), lambda c: c["speed"] / 20),
    Term("westerlies", "track", "b · u₂₀₀", "an upper-level trough / westerlies at the start (recurvature setup) is handled badly", ("u200",),
         lambda c: c["u200"] / 10, group="steering"),
    Term("shear", "track", "b · |V₂₀₀ − V₈₅₀|", "sheared storms: the steering layer the model uses is the wrong depth", ("shr",),
         lambda c: c["shr"] / 10, group="steering"),
    Term("unresolved_core", "track", "b · V_max", "intense storms have a core far smaller than the 165 km grid", ("vmax",),
         lambda c: c["vmax"] / 100, group="vortex"),
    Term("vortex_too_weak", "track", "b · (p_model − p_real)", "the model's vortex is too shallow, so it is steered at the wrong level", ("deficit",),
         lambda c: c["deficit"] / 20, group="vortex"),
    Term("small_storm", "track", "b · 50 / R₃₄", "small storms are barely resolved at all", ("r34",), lambda c: 50.0 / c["r34"], group="vortex"),
    Term("land", "track", "b · land share", "storms over land: friction and terrain break the vortex in the model", ("land",), lambda c: c["land"]),
    Term("recurvature", "track", "b · Δθ (hindsight)", "the real storm turned (right > 0) and the forecast did not follow", ("turn",),
         lambda c: c["turn"] / 90, group="turn"),
    Term("turn_size", "track", "b · |Δθ| (hindsight)", "errors grow wherever the real path bends", ("turn",), lambda c: np.abs(c["turn"]) / 90, group="turn"),
    Term("acceleration", "track", "b · (c_late / c_early − 1) (hindsight)", "the real storm sped up (often in recurvature) and the forecast did not", ("accel",),
         lambda c: np.clip(c["accel"], -1, 3)),
]
DOMAINS.update({"track": TRACK})

# ---------------------------------------------------------------------------------------- track: westerlies (Part N)
# Added 29 Nov 2026 for WindSim hurricane Part N (turns near the westerlies). Same residual convention as TRACK. New
# inputs: dridge (storm latitude minus the subtropical ridge axis, the latitude north of the storm where 500 hPa u
# turns from easterly to westerly at the storm's longitude, deg; > 0 = already in the westerlies), u500p (strongest
# 500 hPa westerly 5-20 deg poleward of the storm, m/s), east (the east unit vector projected on the target axis),
# north (the same for north), and three hindsight inputs from ERA5 along the forecast: dz500 (500 hPa height change
# over the first 48 h in the box 10-25 deg west and 0-15 deg north of the storm, m; < 0 = a trough digging in),
# sdev (our storm's 6 h motion minus ERA5's 850-200 hPa deep-layer-mean wind at our storm's own position, averaged
# over the lead and projected on the target axis, km/h), and sdev_real (the same for the real storm and its real
# motion: propagation the steering flow does not explain, e.g. beta drift).
TRACK_WEST = [
    Term("ridge_side", "track", "b · tanh(Δφ_ridge / 5°) · (ê_east · ê)", "once north of the ridge axis the westerlies take over; the model hands over too early or late",
         ("dridge", "east"), lambda c: np.tanh(c["dridge"] / 5.0) * c["east"], group="ridge"),
    Term("ridge_poleward", "track", "b · tanh(Δφ_ridge / 5°) · (ê_north · ê)", "near the ridge axis the poleward turn comes early or late",
         ("dridge", "north"), lambda c: np.tanh(c["dridge"] / 5.0) * c["north"], group="ridge"),
    Term("jet_push", "track", "b · u₅₀₀,poleward · (ê_east · ê)", "strong westerlies poleward of the storm: the model under- or over-accelerates it east",
         ("u500p", "east"), lambda c: c["u500p"] / 20.0 * c["east"], group="jet"),
    Term("trough_dig", "track", "b · Δz₅₀₀(48 h, upstream) · (ê_east · ê) (hindsight)", "an upstream trough digs in and the forecast misses its timing",
         ("dz500", "east"), lambda c: -c["dz500"] / 60.0 * c["east"], group="trough"),
    Term("steering_error", "track", "b · ⟨c_model − V_DLM⟩ · ê (hindsight)", "our storm does not move with the (real) deep-layer steering flow at its own place",
         ("sdev",), lambda c: c["sdev"] / 10.0, group="steer"),
    Term("propagation", "track", "b · ⟨c_real − V_DLM⟩ · ê (hindsight)", "the real storm drifts off its steering flow (beta drift, vortex-flow interaction) and the model does not",
         ("sdev_real",), lambda c: c["sdev_real"] / 10.0, group="prop"),
    Term("shallow_in_shear", "track", "b · (p_model − p_real) · |V₂₀₀ − V₈₅₀|", "a too-shallow vortex in strong shear is steered by too low a layer",
         ("deficit", "shr"), lambda c: c["deficit"] / 20.0 * c["shr"] / 10.0, group="vortex"),
]
TRACK = TRACK + TRACK_WEST
DOMAINS.update({"track": TRACK})

# ============================================================================================================ InSAR (PROTOCOL-13)
from .insar import INSAR_RATE  # noqa: E402
DOMAINS["insar_rate"] = INSAR_RATE
from .insar import INSAR_GNSS  # noqa: E402
DOMAINS["ground_pairs"] = INSAR_GNSS


# ------------------------------------------------------------------------------------- river reach (flood round 4 E4)
# Terms for a 1D reach built from lidar sections (CHI walls_e4.mjs; E4 failed 1 Dec 2026). Residual r = predicted minus
# gauged level (m). Context: frac_wide (share of the reach's sections that had to widen to the 4.8 km half-width cap),
# glass_share (sections still overtopped at the end), crit_share (sections where the step fell to critical depth),
# reach_over_Lb (gauge spacing over the backwater length), ln_q (log peak flow, m³/s).
FLOOD_REACH = [
    Term("section_overreach", "flood", "b · [sections at the width cap]", "sections widened to the cap count low ground "
         "beyond ridges (neighbouring valleys) as flowing water, so the step runs low (edge sandbox B9; HEC-RAS "
         "ineffective flow areas)", ("frac_wide",), lambda c: np.asarray(c["frac_wide"], np.float64)),
    Term("overtopped_share", "flood", "b · glass sections / sections", "water stands above both section ends: the "
         "section cannot hold the flow and its area is open-ended", ("glass_share",), lambda c: np.asarray(c["glass_share"], np.float64)),
    Term("critical_share", "flood", "b · critical sections / sections", "steep water (rapids, falls) passes critical "
         "depth, so the downstream level cannot reach upstream (edge sandbox B10)", ("crit_share",),
         lambda c: np.asarray(c["crit_share"], np.float64)),
    Term("reach_length", "flood", "b · ln(1 + L / Lb)", "the longer the reach in backwater lengths, the more section "
         "error accumulates", ("reach_over_Lb",), lambda c: np.log1p(np.asarray(c["reach_over_Lb"], np.float64))),
    Term("small_river", "flood", "b · ln Q", "small rivers sit in lidar noise and steep ground", ("ln_q",), lambda c: np.asarray(c["ln_q"], np.float64)),
]

# Protocol 23 (2 Dec 2026): the ~1 m low miss left after the E5/E6 tool faults were fixed. Context adds S (reach slope),
# end_gap_m (metres from the last 200 m section to the upper gauge), d_bf (bankfull depth at the upper gauge, m),
# ngvd29 (upper gauge on NGVD29), and, once fetched, map_datum (upper gauge's altitude interpolated from a topographic
# map, USGS alt_meth_cd M) and datum_acy_m (USGS alt_acy_va, m).
FLOOD_REACH2 = [
    Term("steep_roughness", "flood", "b · ln max(1, S / 0.002)", "high-gradient streams (S > 0.002) carry far more "
         "resistance than a fixed channel n of 0.035 (Jarrett 1984, cited in USGS WRI 85-4317), and their mean Froude "
         "number sits near 1 (Grant 1997, WRR 33(2)), so the step runs shallow there", ("S",),
         lambda c: np.log(np.maximum(1.0, np.asarray(c["S"], np.float64) / 0.002))),
    Term("end_gap", "flood", "b · S · gap", "the last section sits up to 200 m below the gauge, so the level is read "
         "S·gap low; coefficient -1 means that is the whole story", ("S", "end_gap_m"),
         lambda c: np.asarray(c["S"], np.float64) * np.asarray(c["end_gap_m"], np.float64)),
    Term("bankfull_depth", "flood", "b · d_bf", "the carve's size: a wrong bankfull depth moves the level by a share of "
         "it", ("d_bf",), lambda c: np.asarray(c["d_bf"], np.float64)),
    Term("ngvd29_gauge", "flood", "b · [NGVD29]", "an NGVD29 gauge converted to NAVD88 carries a datum error",
         ("ngvd29",), lambda c: np.asarray(c["ngvd29"], np.float64)),
    Term("map_datum", "flood", "b · [datum from a topographic map]", "the gauge's own altitude was read off a "
         "topographic map (USGS alt_meth_cd M), so the measured level itself is off", ("map_datum",),
         lambda c: np.asarray(c["map_datum"], np.float64)),
    Term("datum_accuracy", "flood", "b · stated datum accuracy", "the larger the gauge's stated altitude accuracy "
         "(USGS alt_acy_va), the larger the miss", ("datum_acy_m",), lambda c: np.asarray(c["datum_acy_m"], np.float64)),
]

# Protocol 24 (physics/PROTOCOL-24.md): what carries FloodSim 2D's misses at the RT-2 gauges. Written before any RT-2
# level was read.
FLOOD_RT2 = [
    Term("hidden_bed", "flood", "b · max(0, lidar at the gauge − lowest measured level)", "hydro-flattened lidar shows "
         "the flight-day water, not the bed; the hidden channel conveys flow the model lacks, so the model reads high "
         "(edge sandbox B5: 2 m hidden, +0.34 m)", ("hidden_m",), lambda c: np.maximum(0.0, np.asarray(c["hidden_m"], np.float64))),
    Term("steep_roughness", "flood", "b · ln max(1, S / 0.002)", "high-gradient streams carry more resistance than "
         "the default table gives (Jarrett 1984, cited in USGS WRI 85-4317), so the model runs low there", ("S",),
         lambda c: np.log(np.maximum(1.0, np.asarray(c["S"], np.float64) / 0.002))),
    Term("overbank", "flood", "b · ln max(1, Q_top / Q2)", "above bankfull the floodplain carries flow, and its "
         "land-cover roughness starts to set the level (edge sandbox B4: n 0.06 → 0.12, +0.43 m)", ("q_top", "q2"),
         lambda c: np.log(np.maximum(1.0, np.asarray(c["q_top"], np.float64) / np.asarray(c["q2"], np.float64)))),
    Term("bridge_at_gauge", "flood", "b · [bridge within 100 m]", "bare-earth lidar drops the deck and keeps the "
         "opening, but abutments and piers narrow the real section; FloodSim has no bridge model", ("bridge",),
         lambda c: np.asarray(c["bridge"], np.float64)),
    Term("bankfull_depth", "flood", "b · d_bf", "bigger rivers hide more channel below the flight-day water",
         ("d_bf",), lambda c: np.asarray(c["d_bf"], np.float64)),
]



# ============================================================================================================ PROTOCOL-27
# HeatSim cycle 1 triage (6 Dec 2026). Readings: network-mean street error per city-hour (R1) and the open-site node's
# error at official stations (R2). Standard forms; constants free. physics/PROTOCOL-27.md.
def _h1(n, f, m, fn, keys, group=None, physics=True):
    return Term(n, "heat_c1", f, m, keys, fn, group=group, physics=physics)


HEAT_C1 = [
    _h1("operator", "b · (T_open − T_ERA5) at stations", "the level carries the station stand-in's own error into the streets",
        lambda c: c["op"], ("op",)),
    _h1("sun", "b · S", "daytime heating too weak or strong", lambda c: c["S"], ("S",), group="sun"),
    _h1("sun_lag", "b · dS/dt", "sunlight arrives late or early (ERA5 hour-ending convention)", lambda c: c["dS"], ("dS",)),
    _h1("sensor_rad", "b · S / √U", "passive-shield radiation error on the street sensors, or real sunlit-street heat", lambda c: c["S"] / np.sqrt(c["U"]),
        ("S", "U"), group="sun"),
    _h1("timing", "b · dT_obs/dt", "the model's cycle runs late (b<0 in model−obs) or early: storage or time labels", lambda c: c["dT"], ("dT",)),
    _h1("evening_storage", "b · [sun down] · e^(−t/3h)", "canyon heat released too slowly or too strongly after sunset", lambda c: c["eve"], ("eve",)),
    _h1("shallow_bl", "b · [sun down] / h_BL", "the night layer is too shallow or deep for the heat released", lambda c: c["night"] * 100.0 / c["hbl"],
        ("night", "hbl")),
    _h1("calm", "b · 1/U", "ventilation too strong or weak", lambda c: 1.0 / c["U"], ("U",)),
    _h1("clear_night", "b · [sun down] · (1 − cloud)", "clear nights cool more or less than modelled", lambda c: c["night"] * (1 - c["cloud"]),
        ("night", "cloud")),
    _h1("qf_shape", "b · (q_f shape − 1)", "anthropogenic heat timing", lambda c: c["qf"], ("qf",)),
    _h1("diurnal_shape", "a·sin(2πh/24) + b·cos(2πh/24)", "a daily shape with no physics name (control)", lambda c: _harm(c["hl"], 24.0),
        ("hl",), physics=False),
]
DOMAINS["heat_c1"] = HEAT_C1
# Protocol 28 (physics/PROTOCOL-28.md, 6 Dec 2026): what sets a gauge's measured channel against the Bieger nationwide
# curve (FloodSim BED-1, 91 non-RT gauges). y = ln(measured / Bieger) for depth or width. Context: area_km2, q2 (m³/s),
# division (Bieger physiographic division from the state, crude).
FLOOD_BED = [
    Term("bed_area", "flood", "b · ln A", "the curve's exponent on drainage area is off for these gauges (Bieger 2015: "
         "area is a weaker predictor than bankfull discharge)", ("area_km2",), lambda c: np.log(np.asarray(c["area_km2"], np.float64))),
    Term("bed_runoff", "flood", "b · ln(Q2 / A)", "wetter catchments cut bigger channels for the same area (bankfull "
         "geometry follows discharge, Leopold & Maddock)", ("q2", "area_km2"),
         lambda c: np.log(np.asarray(c["q2"], np.float64) / np.asarray(c["area_km2"], np.float64))),
    Term("bed_division", "flood", "δ per Bieger division", "the regional curve differs by physiographic division (Bieger "
         "2015 Supplementary Table 1)", ("division",), lambda c: _onehot(c["division"]), group="offset", physics=False),
]
DOMAINS["flood_bed"] = FLOOD_BED

# Flood cycle 1 (6 Dec 2026, FloodSim benchmarks/cycles/c1; written before any RT-3 level was read): terms for the
# triage after RT-3, from what cycle 1's sandbox found. r = measured − model (m). Context: area_km2, q2 (m³/s), d_bf
# (bankfull depth the build used, m), w_bf (m), dx (cell size, m).
def _bieger_d(A): return 0.30 * np.power(np.asarray(A, np.float64), 0.213)


FLOOD_C1 = [
    Term("bed_law", "flood", "b · D_Bieger(A) · (exp(0.967 + 0.327 ln(Q2/A)) − 1)", "the channel the build carved (or left "
         "hidden) is smaller than the runoff law from BED-1 says (Protocol 28): the model has too little conveyance and "
         "reads high, so b < 0", ("area_km2", "q2"),
         lambda c: _bieger_d(c["area_km2"]) * (np.exp(0.967 + 0.327 * np.log(np.clip(np.asarray(c["q2"], np.float64) /
                                                np.asarray(c["area_km2"], np.float64), 0.03, 1.5))) - 1.0)),
    Term("wall_deficit", "flood", "b · d_bf · (0.4 ln(1 + 2 d_bf / w_bf))", "a 2D model has no bank friction (F27); cycle 1's "
         "sloped-bank perimeter term recovered only 40 % of it (S5 failed), so narrow deep channels still read low: b > 0",
         ("d_bf", "w_bf"), lambda c: np.asarray(c["d_bf"], np.float64) * 0.4 * np.log1p(2 * np.asarray(c["d_bf"], np.float64) /
                                                                                       np.maximum(np.asarray(c["w_bf"], np.float64), 0.5))),
    Term("cells_across", "flood", "b · dx / w_bf", "fewer cells across the channel, larger raster width error (F27)",
         ("dx", "w_bf"), lambda c: np.asarray(c["dx"], np.float64) / np.maximum(np.asarray(c["w_bf"], np.float64), 0.5)),
]
DOMAINS["flood_c1"] = FLOOD_C1

# Cycle 2 flood triage, lead B1 (FloodSim benchmarks/cycles/c2/BRIDGE-LEAD.md, 8 Dec 2026): a road bridge at the gauge.
# B1 step 1 passed its line as written (partial rho 0.43, area-matched gap 0.53 m), but through the bridge's presence,
# not the modelled water-surface step (rho -0.03 within bridge sites; 0.13 with the reach's normal fall removed), and
# the lidar shows no fill under the decks (fill_h ~ 0). Open mechanism; these terms let later triage test them.
FLOOD_C2 = [
    Term("bridge_at_gauge", "flood", "b · 1[road bridge 0-100 m above the gauge]", "rivers whose gauge sits just below a "
         "bridge read high (B1: 9 DEV sites, median 1.07 vs 0.52 m); b > 0 if the cause is local to bridges", ("bridge",),
         lambda c: np.asarray(c["bridge"], np.float64)),
    Term("bridge_ws_step", "flood", "b · (Δh_bridge − S·L)", "the modelled water-surface drop across the bridge beyond the "
         "reach's normal fall: backwater the model makes at the deck (H1); B1 found rho 0.13", ("ws_step", "slope", "step_len"),
         lambda c: np.asarray(c["ws_step"], np.float64) - np.asarray(c["slope"], np.float64) * np.asarray(c["step_len"], np.float64)),
    Term("bridge_fill", "flood", "b · h_fill", "lidar ground under the deck above the bed beside it (H1, a fill or deck "
         "left in the DEM); B1 found ~0 at every site", ("fill_h",), lambda c: np.asarray(c["fill_h"], np.float64)),
    Term("scour_below_bridge", "flood", "b · 1[bridge] · exp(−x_g / W)", "a scour hole or constricted section just "
         "below a bridge that the lidar cannot see (water returns): the model bed at a gauge a few widths below the deck "
         "is too high, so it reads high; decays with the gauge's distance x_g in bankfull widths W (untested, H5)",
         ("bridge", "x_gauge", "w_bf"),
         lambda c: np.asarray(c["bridge"], np.float64) * np.exp(-np.asarray(c["x_gauge"], np.float64) / np.maximum(np.asarray(c["w_bf"], np.float64), 1.0))),
]
DOMAINS["flood_c2"] = FLOOD_C2

# Flood cycle 2 triage (Protocol 29, physics/PROTOCOL-29.md, 8 Dec 2026). r = model − measured at the RT-3 intermediate
# high row (m), 23 DEV gauges. Context: deficit (model's lowest bed at the gauge − lowest measured stage, m; > 0 = the
# measured water ran below the model's bed, so the bed is too high), d_flight (BED-3 mean depth at 0.1·Q2, m: the water
# the lidar was flown over and could not see), d_bf (BED-3 bankfull depth), S, q_top, q2, bridge, x_gauge, w_bf.
FLOOD_C2B = [
    Term("bed_deficit", "flood", "b · (z_bed,model − z_obs,min)", "the measured river ran below the model's lowest bed at "
         "the gauge: the bed is too high there (hidden channel or scour), so the model reads high: b > 0", ("deficit",),
         lambda c: np.asarray(c["deficit"], np.float64)),
    Term("flight_depth", "flood", "b · D_BED3(0.1·Q2)", "the hidden part of the channel is the water the lidar was flown "
         "over (a low flow), not the bankfull section F1b carved; a deeper flight-day river hides more: b > 0", ("d_flight",),
         lambda c: np.asarray(c["d_flight"], np.float64)),
    Term("flight_share", "flood", "b · D_BED3(0.1·Q2) / D_BED3(Q2)", "the share of the bankfull section hidden on the flight "
         "day; a larger share means more conveyance missing at the scored flows: b > 0", ("d_flight", "d_bf"),
         lambda c: np.asarray(c["d_flight"], np.float64) / np.maximum(np.asarray(c["d_bf"], np.float64), 0.1)),
]
DOMAINS["flood_c2b"] = FLOOD_C2B

# Riverbed data brief (7 Dec 2026, project files flood-riverbed/RIVERBED-DATA-OPTIONS.md; written before any case ran).
# For the cycle 2 triage on the 23 DEV sites of FloodSim PR 44. r = measured − model (m). Context: a_meas (in-bank channel
# area from USGS channel-measurements at the gauge, m²), a_model (area under the build's lidar water plus carve at the same
# flow, m²), sand (1 where the gauge's channel_material is sand, else 0), q (scored flow, m³/s), q2 (m³/s),
# big_flood_since_lidar (1 if a flow above Q10 passed between the lidar flight and the event, else 0).
FLOOD_RIVERBED = [
    Term("area_deficit", "flood", "b · ln(A_measured / A_model)", "the build's channel holds less area than USGS measured at "
         "the gauge, so the model reads high: b < 0", ("a_meas", "a_model"),
         lambda c: np.log(np.maximum(np.asarray(c["a_meas"], np.float64), 1e-3) /
                          np.maximum(np.asarray(c["a_model"], np.float64), 1e-3))),
    Term("sand_bed", "flood", "b · [sand] · ln(Q / Q2)", "on sand beds, ripples and dunes wash out as flow rises, so roughness "
         "falls with flow (USGS Kootenai: ~1 m of stage from bedform change); a fixed n reads high at big flows: b < 0",
         ("sand", "q", "q2"),
         lambda c: np.asarray(c["sand"], np.float64) * np.log(np.maximum(np.asarray(c["q"], np.float64), 1e-6) /
                                                               np.maximum(np.asarray(c["q2"], np.float64), 1e-6))),
    Term("lidar_age", "flood", "b · [flood > Q10 between lidar and event]", "the channel was scoured or filled after the "
         "lidar was flown (USGS rating shifts), so the lidar bed is stale", ("big_flood_since_lidar",),
         lambda c: np.asarray(c["big_flood_since_lidar"], np.float64), group="offset", physics=False),
]
DOMAINS["flood_riverbed"] = FLOOD_RIVERBED

# ---------------------------------------------------------------------------------------- track: cycle 1 live terms
# Added 6 Dec 2026 for WindSim hurricane cycle 1 triage (pipeline v1.0, phase 0). Same residual convention as TRACK
# (error at one lead split along / across the real path, scaled by its spread). Every input is known when the forecast
# is issued, so a winning term is a candidate live fix, not a diagnosis. Inputs: fdisp (our forecast's displacement
# from the start, projected on the target axis, km), mturn (our forecast's own heading change between its first and
# last 12 h, deg, right > 0), imot (our first-12 h motion minus the real start motion from the last 6 h best track,
# projected, km/h), spin (1 - our vortex depth at the lead / our depth at 6 h; > 0 = our vortex spins down), lagd (the
# 12 h older run's position at the same valid time minus this run's, projected, km), u200m and shrm (our own model's
# 200 hPa zonal wind and shear at our storm, half way through the lead, m/s).
TRACK_C1 = [
    Term("stretch", "track", "b · F · ê", "the forecast moves the storm a fixed share too short (or too far): a multiplicative slow bias",
         ("fdisp",), lambda c: c["fdisp"] / 100.0, group="speed"),
    Term("under_turn", "track", "b · Δθ_model", "the model turns the storm the right way but not far enough (damped turns)",
         ("mturn",), lambda c: c["mturn"] / 90.0, group="turn"),
    Term("init_motion", "track", "b · (c_model,12h − c₀) · ê", "the forecast starts off at the wrong speed or heading and carries it on",
         ("imot",), lambda c: c["imot"] / 10.0, group="init"),
    Term("spin_down_drift", "track", "b · (1 − d_L / d_6)", "our vortex weakens over the lead, so it is steered by too low a layer",
         ("spin",), lambda c: c["spin"], group="vortex"),
    Term("lag_disagree", "track", "b · (x_older − x) · ê", "the 12 h older run disagrees, and splitting the difference helps (b ≈ 0.5 = averaging)",
         ("lagd",), lambda c: c["lagd"] / 100.0, group="lag"),
    Term("model_westerlies", "track", "b · u₂₀₀(L/2, own)", "our own forecast puts westerlies over the storm mid-lead and handles them badly",
         ("u200m",), lambda c: c["u200m"] / 10.0, group="steering"),
    Term("model_shear", "track", "b · |V₂₀₀ − V₈₅₀|(L/2, own)", "our own forecast shears the storm mid-lead", ("shrm",),
         lambda c: c["shrm"] / 10.0, group="steering"),
]
DOMAINS["track_c1"] = TRACK_C1


# ============================================================================================================ PROTOCOL-31
# Research terms for HeatSim street-air error (9 Dec 2026, physics/PROTOCOL-31.md). Same residual as heat_c1
# (model - observed street air, K). Sources per term in the protocol. Constants free.
def _h2(n, f, m, fn, keys, group=None, physics=True):
    return Term(n, "heat_c2", f, m, keys, fn, group=group, physics=physics)


HEAT_C2 = [
    _h2("shield_rad", "b · S / U", "passive radiation shields on street sensors read warm in strong sun and light wind",
        lambda c: c["S"] / c["U"], ("S", "U"), group="shield"),
    _h2("shield_dir", "b · S_dir / U", "the same, for sensors standing in the direct beam", lambda c: c["Sdir"] / c["U"], ("Sdir", "U"), group="shield"),
    _h2("ld_gap", "b · (L↓_ERA5 − L↓_formula)", "HeatSim's clear-sky longwave formula misses the sky's real warmth",
        lambda c: c["ldgap"], ("ldgap",), group="ld"),
    _h2("ld_gap_night", "b · [sun down] · (L↓_ERA5 − L↓_formula)", "the longwave miss, at night only", lambda c: c["night"] * c["ldgap"],
        ("night", "ldgap"), group="ld"),
    _h2("diffuse", "b · S_dif", "diffuse light reaches shaded canyons; beam light does not", lambda c: c["Sdif"], ("Sdif",)),
    _h2("low_sun", "b · S · (1 − sin β)", "low sun lights walls rather than roofs and roads (facade timing, SOLWEIG walls)",
        lambda c: c["S"] * (1 - c["sinb"]), ("S", "sinb")),
    _h2("heatwave_memory", "b · (T̄_72h − T̄_30d)", "multi-day build-up of stored heat in the city fabric",
        lambda c: c["hw"], ("hw",)),
    _h2("dry_soil", "b · S · sm", "evaporation from soil and lawns (wetter soil, cooler open sites)", lambda c: c["S"] * c["sm"], ("S", "sm")),
    _h2("after_rain", "b · e^(−t_rain / 12 h)", "wet surfaces cool by evaporation after rain", lambda c: c["wet"], ("wet",)),
    _h2("vpd_day", "b · [sun up] · VPD", "tree and lawn transpiration grows with vapour pressure deficit",
        lambda c: (1 - c["night"]) * c["vpd"], ("night", "vpd")),
    _h2("weekend", "b · [Sat, Sun]", "less traffic heat on weekends (LQF cuts traffic 20 %)", lambda c: c["wkend"], ("wkend",)),
    _h2("deep_bl_day", "b · [sun up] · 1000 / h_BL", "a deep afternoon mixed layer dilutes street heat",
        lambda c: (1 - c["night"]) * 1000.0 / c["hbl"], ("night", "hbl")),
]
DOMAINS["heat_c2"] = HEAT_C2

# Downstream controls on a river gauge (11 Dec 2026, asked by the river thread after the surveyed-bed carve G36 left MN +0.32 m
# and NH +0.56 m too high; written before any control finding was seen). r = measured − model (m), so a model that reads high
# has r < 0. Context per gauge and event, all from the build and the run, none from the measured stage:
# depth_m (model flow depth at the gauge), slope (bed slope of the gauge reach), l_bw = depth_m / slope (backwater length, m);
# hump_m (highest bed or lidar point above the gauge-reach bed line within l_bw downstream, m), w_gauge and w_min_down (wetted
# width at the gauge and the narrowest within l_bw downstream, m), n_cross_down (road or rail crossings within l_bw downstream),
# l_out_m (distance from the gauge to the model's outlet boundary along the channel, m), s_down (bed slope over l_bw downstream).
_f = lambda c, k: np.asarray(c[k], np.float64)
_lbw = lambda c: np.maximum(_f(c, "depth_m"), 0.05) / np.maximum(_f(c, "slope"), 1e-5)
FLOOD_DOWNSTREAM = [
    Term("sill_head", "flood", "b · hump / depth", "a bed or lidar hump below the gauge (a riffle, a weir, or the lidar's water "
         "surface read as bed) holds water up like a sill; if the hump is not real the model reads high: b < 0", ("hump_m", "depth_m"),
         lambda c: _f(c, "hump_m") / np.maximum(_f(c, "depth_m"), 0.05)),
    Term("constriction", "flood", "b · ln(W_gauge / W_min downstream)", "a narrowing below the gauge (bridge opening, a deck burned "
         "in as solid, a missing culvert) backs water up; if the model's opening is tighter than the real one it reads high: b < 0",
         ("w_gauge", "w_min_down"), lambda c: np.log(np.maximum(_f(c, "w_gauge"), 0.1) / np.maximum(_f(c, "w_min_down"), 0.1))),
    Term("crossings_below", "flood", "b · n crossings within the backwater length", "each crossing below the gauge is a place where "
         "lidar deck returns or an unmodeled opening can dam the channel", ("n_cross_down",), lambda c: _f(c, "n_cross_down"),
         physics=False),
    Term("outlet_near", "flood", "b · exp(−L_outlet / L_backwater)", "the outlet boundary sits inside the gauge's backwater reach, so "
         "its assumed level or slope sets the gauge's stage", ("l_out_m", "depth_m", "slope"), lambda c: np.exp(-_f(c, "l_out_m") / _lbw(c))),
    Term("slope_break", "flood", "b · ln(S_reach / S_downstream)", "the channel flattens below the gauge, so the water surface backs "
         "up into the gauge reach (M1 curve); a fixed roughness or a short domain mis-sizes that", ("slope", "s_down"),
         lambda c: np.log(np.maximum(_f(c, "slope"), 1e-5) / np.maximum(_f(c, "s_down"), 1e-5))),
]
DOMAINS["flood_downstream"] = FLOOD_DOWNSTREAM

# Protocol 40 (heat cycle 2, fix 2): what sits around a street sensor. Rows are sensors, the target a fixed day or night
# offset (model - observed, centred per network). Fractions from ESA WorldCover 10 m; elevation from Copernicus GLO-30;
# *_cell from HeatSim's own 300 m layers (so *_sub is what lies inside the cell, which the model cannot see).
def _hs(n, f, m, fn, keys, group=None):
    return Term(n, "heat_site", f, m, keys, fn, group=group, physics=True)


HEAT_SITE = [
    _hs("tree50", "b · f_tree(50 m)", "a canopy right over or beside the sensor shades and cools it", lambda c: c["tree50"], ("tree50",), group="tree"),
    _hs("tree100", "b · f_tree(100 m)", "tree cover within 100 m cools street air (Bosch et al., Zurich)", lambda c: c["tree100"], ("tree100",), group="tree"),
    _hs("tree250", "b · f_tree(250 m)", "a leafy neighbourhood cools by evapotranspiration and shade", lambda c: c["tree250"], ("tree250",), group="tree"),
    _hs("built100", "b · f_built(100 m)", "paving and walls close by store heat and block the sky", lambda c: c["built100"], ("built100",), group="built"),
    _hs("built250", "b · f_built(250 m)", "a dense built neighbourhood", lambda c: c["built250"], ("built250",), group="built"),
    _hs("low100", "b · f_grass/shrub/crop(100 m)", "open lawns and fields cool fast at night", lambda c: c["low100"], ("low100",)),
    _hs("water_near", "b · e^(−d_water / 200 m)", "lakes and rivers damp the daily swing", lambda c: np.exp(-np.minimum(c["water_dist"], 1000.0) / 200.0), ("water_dist",)),
    _hs("elev_rel", "b · (z − z̄_network) / 100 m", "higher sensors are cooler (lapse rate) and catch cold-air drainage less",
        lambda c: c["elev_rel"] / 100.0, ("elev_rel",)),
]
HEAT_SITE_CELL = [
    _hs("tree_cell", "b · f_tree(300 m cell)", "the tree cover HeatSim already uses", lambda c: c["tree_cell"], ("tree_cell",), group="tree_cell"),
    _hs("built_cell", "b · f_built(300 m cell)", "the built cover HeatSim already uses", lambda c: c["built_cell"], ("built_cell",), group="built_cell"),
    _hs("bh_cell", "b · h_building(cell) / 10 m", "building height HeatSim already uses", lambda c: c["bh_cell"] / 10.0, ("bh_cell",)),
    _hs("tree_sub", "b · (f_tree(100 m) − f_tree(cell))", "trees at the sensor that the 300 m cell averages away", lambda c: c["tree100"] - c["tree_cell"], ("tree100", "tree_cell"), group="tree"),
    _hs("built_sub", "b · (f_built(100 m) − f_built(cell))", "paving at the sensor that the 300 m cell averages away", lambda c: c["built100"] - c["built_cell"], ("built100", "built_cell"), group="built"),
]
DOMAINS["heat_site"] = HEAT_SITE + HEAT_SITE_CELL


# Protocol 42H (heat cycle 2, fix 4): is the slab-lag pair's correction the right strength? ctx["pshift"] is, per city-hour,
# the network-mean street air (with station level) with the pair minus without it.
def _hp(n, f, m, fn, keys):
    return Term(n, "heat_pair", f, m, keys, fn, physics=True)


HEAT_PAIR = [
    _hp("pair_shift", "b · ΔT_pair", "the slab-lag pair moves street air by the wrong amount (b > 0: too strong)", lambda c: c["pshift"], ("pshift",)),
    _hp("pair_shift_day", "b · [sun up] · ΔT_pair", "the pair's daytime correction is the wrong size", lambda c: (1 - c["night"]) * c["pshift"], ("night", "pshift")),
    _hp("pair_shift_night", "b · [sun down] · ΔT_pair", "the pair's night correction is the wrong size", lambda c: c["night"] * c["pshift"], ("night", "pshift")),
]
DOMAINS["heat_pair"] = HEAT_PAIR

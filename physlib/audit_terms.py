"""Audit terms (Protocol 25, 5 Dec 2026): domain terms for the misses an independent audit of FloodSim, FireSim and
WindSim names as most likely, each from a source opened in the audit (project files model-audit/research/*.md).

Residual conventions are the library's (terms.py): flood r = measured - model level (m) at a gauge or mark; fire
r = observed - model (burned 0/1 or arrival) per cell or site; wind r = ln(reference / model speed) per point.
Every term reads named inputs from ctx and is skipped when they are missing.
"""
import numpy as np

from .engine import Term

G0 = 9.81


def _v(c, k): return np.asarray(c[k], np.float64)


# ============================================================================================================ flood
# Sources: TUFLOW bridge form-loss (FLC 0.2-0.42), Neal et al. 2021 GVF bed inversion, Jarrett 1984 (USGS WRI 84-4247)
# n = 0.39 S^0.38 R^-0.16 (R in ft), Arcement & Schneider (USGS WSP 2339), F27 (FloodSim wall friction).
def _jarrett(S, R_m):
    R_ft = np.maximum(R_m, 0.05) / 0.3048
    return 0.39 * np.power(np.maximum(S, 1e-5), 0.38) * np.power(R_ft, -0.16)


AUDIT_FLOOD = [
    Term("bridge_afflux", "flood", "b · K_ref V²/(2g) · e^(−x_b/L_b)",
         "a bridge below the gauge backs water up and the model has no form loss there (FloodSim has none; TUFLOW "
         "layered FLC). Positive b: the real river stands higher than modelled", ("v_bridge", "x_bridge", "l_back"),
         lambda c: 0.3 * _v(c, "v_bridge") ** 2 / (2 * G0) * np.exp(-_v(c, "x_bridge") / np.maximum(_v(c, "l_back"), 1.0))),
    Term("deck_contact", "flood", "b · max(0, η_model − z_soffit)",
         "the water reaches the bridge deck (pressure flow): losses jump and the model, with no deck, reads low",
         ("eta_model", "z_soffit"), lambda c: np.maximum(0.0, _v(c, "eta_model") - _v(c, "z_soffit"))),
    Term("backwater_bed", "flood", "b · (1 − h_n / h_GVF) at bankfull",
         "the carved bed was sized from uniform flow where backwater sets the depth (Neal 2021): the carve is too "
         "shallow or deep in proportion to the backwater share", ("h_normal_bf", "h_gvf_bf"),
         lambda c: 1.0 - _v(c, "h_normal_bf") / np.maximum(_v(c, "h_gvf_bf"), 1e-3)),
    Term("jarrett_n", "flood", "0.6 · h · ln(n_Jarrett(S, R) / n_model)",
         "channel roughness should rise with slope (Jarrett 1984) instead of one n 0.035: steep reaches run deeper "
         "than modelled. Coefficient fixed at the Manning depth exponent 0.6 times the depth", ("slope", "depth", "n_model"),
         lambda c: 0.6 * _v(c, "depth") * np.log(_jarrett(_v(c, "slope"), _v(c, "depth")) / _v(c, "n_model"))),
    Term("storage_deficit", "flood", "b · (Q_in − Q_gauge) / Q_in at the read time",
         "the reach was still filling (or draining) when read: a tool-field term, needs no measured level",
         ("q_in", "q_gauge"), lambda c: (_v(c, "q_in") - _v(c, "q_gauge")) / np.maximum(_v(c, "q_in"), 1e-6)),
    Term("narrow_wall", "flood", "b · ln(1 + 2h/W)",
         "a 2D model has no bank-wall friction (F27): narrow deep channels read low", ("depth", "width"),
         lambda c: np.log1p(2 * _v(c, "depth") / np.maximum(_v(c, "width"), 0.5))),
]

# ============================================================================================================ fire
# Sources: Scott & Burgan 2005 (RMRS-GTR-153) dynamic curing; Finney et al. 2009 containment; Balch et al. 2022
# night-time VPD threshold; Cardil et al. (grass/shrub over-prediction); Mockrin 2023 (canopy near homes).
AUDIT_FIRE = [
    Term("cure_deficit", "fire", "b · max(0, (m_herb − 0.30) / 0.90)",
         "the cell was greener than the fully cured fuel the model assumes: over-burn where b < 0 (r = obs − model)",
         ("m_herb",), lambda c: np.clip((_v(c, "m_herb") - 0.30) / 0.90, 0.0, 1.0)),
    Term("irrigated_evt", "fire", "b · [EVT agricultural, pasture or developed open space]",
         "irrigated land burns in the model as cured grass", ("irrigated",), lambda c: _v(c, "irrigated")),
    Term("green_share", "fire", "b · share of cells within 300 m upwind with NDVI above the dry-season 75th pct",
         "the fire runs into green fuel the model treats as cured", ("green_share",), lambda c: _v(c, "green_share")),
    Term("low_growth_run", "fire", "b · ln(1 + hours of < 1 %/h perimeter growth before arrival)",
         "fires that have stalled get held (Finney 2009); the model never holds them", ("low_growth_h",),
         lambda c: np.log1p(_v(c, "low_growth_h"))),
    Term("night_vpd_below", "fire", "b · [night and VPD below threshold]",
         "night-time humidity barrier (Balch 2022): the model keeps spreading at night", ("night_low_vpd",),
         lambda c: _v(c, "night_low_vpd")),
    Term("ign_burnable_250", "fire", "b · share of burnable cells within 250 m of ignition",
         "point ignition in a non-burnable patch: survival is a coin flip (Almeda)", ("ign_burnable",),
         lambda c: _v(c, "ign_burnable")),
]

# ============================================================================================================ wind
# Sources: Guo et al. 2002 forcing; regularised LBM (Latt & Chopard 2006) drops the first moment of f - feq;
# Han, Ooka & Kikumoto 2020 (bounce-back wall-shear deficit); shear-improved Smagorinsky (Leveque et al. 2007).
AUDIT_WIND = [
    Term("force_moment", "wind", "b · ln(1.5 − 1/(2τ))",
         "body forces (ground and wall log-law drag) act at (1.5 − 1/(2τ)) of their strength: the regularised "
         "collision drops the −F/2 first moment, so near-ground air runs too fast where τ is near 0.5", ("tau_local",),
         lambda c: np.log(1.5 - 0.5 / np.maximum(_v(c, "tau_local"), 0.5))),
    Term("bb_deficit", "wind", "b · e^(−wall_cells/3) · ln(y1+ / 11)",
         "bounce-back on a coarse grid gives the wrong wall drag, growing with the first cell's y+", ("wall_cells", "y1plus"),
         lambda c: np.exp(-_v(c, "wall_cells") / 3.0) * np.log(np.maximum(_v(c, "y1plus"), 11.0) / 11.0)),
    Term("sgs_wall", "wind", "b · e^(−wall_cells/4) · ln(ν_t / ν_t,cap)",
         "Smagorinsky eddy viscosity near walls exceeds a wall-capped value: over-dissipation slows near-wall cells",
         ("wall_cells", "nut_ratio"), lambda c: np.exp(-_v(c, "wall_cells") / 4.0) * np.log(np.maximum(_v(c, "nut_ratio"), 1.0))),
    Term("avg_noise", "wind", "b · σ_i / O_i",
         "the point's own averaging noise: part of the scatter is unconverged statistics, not physics", ("avg_sigma_rel",),
         lambda c: _v(c, "avg_sigma_rel"), physics=False),
]

AUDIT = {"flood": AUDIT_FLOOD, "fire": AUDIT_FIRE, "wind": AUDIT_WIND}

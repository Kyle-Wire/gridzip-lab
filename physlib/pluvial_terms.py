"""Pluvial (street ponding) terms (Protocol 31, 9 Dec 2026): domain terms for FloodSim's misses at street sensors and
high-water marks where rain, not a river, makes the flood. Written from the flood coverage audit (project files
flood-coverage/FLOOD-COVERAGE-AUDIT.md) and the drain-data options brief (flood-drains/DRAIN-DATA-OPTIONS.md).

Residual convention is the library's: r = measured - model depth (m) at a sensor or mark, so a positive coefficient
means the real street stood deeper than the model. Every term reads named inputs from ctx and is skipped when they
are missing.

Sources opened: FloodSim docs/METHODS.md 5.9-5.11 (Forest Hills: a synthetic sewer sized for the 10-yr storm never
surcharged; rain 0.8 of gauges), FloodSim benchmarks/physics/street/REPORT.md (F12 2 m cells close 1 m gaps, F16
"sized for the 10-yr storm is not a 10-yr sewer", F21 grates on a grade take under half of HEC-22, F23 surface-only
is a ceiling), "Urban pluvial flood modelling in the absence of sewer drainage network data", J. Hydrol. 2024
(virtual sewer vs real: over-estimates drainage capacity in zones).
"""
import numpy as np

from .engine import Term


def _v(c, k): return np.asarray(c[k], np.float64)


FLOOD_PLUVIAL = [
    Term("drain_overcapacity", "flood", "b · max(0, i_peak − i_real) / i_model",
         "the model's synthetic pipes are sized for a bigger storm (i_model) than the real sewer carries (i_real, from "
         "the city's design standard or its era): above i_real the real street floods and the model's drains keep up",
         ("i_peak", "i_real", "i_model"),
         lambda c: np.maximum(0.0, _v(c, "i_peak") - _v(c, "i_real")) / np.maximum(_v(c, "i_model"), 1.0)),
    Term("rain_ratio", "flood", "b · (P_gauge − P_model) · A_c / A_p",
         "the run's rain is off against nearby gauges; in a ponding basin the depth error is the rain error times the "
         "ratio of contributing to ponded area", ("p_gauge", "p_model", "a_contrib", "a_pond"),
         lambda c: (_v(c, "p_gauge") - _v(c, "p_model")) * _v(c, "a_contrib") / np.maximum(_v(c, "a_pond"), 1.0)),
    Term("basin_fill", "flood", "b · min(P · A_c / A_p, h_spill)",
         "volume balance of the low point: what the no-drain ceiling would be, capped at the spill height. A positive "
         "b says the answer sits toward the ceiling (drains matter less than modelled)", ("p_model", "a_contrib", "a_pond", "h_spill"),
         lambda c: np.minimum(_v(c, "p_model") * _v(c, "a_contrib") / np.maximum(_v(c, "a_pond"), 1.0), _v(c, "h_spill"))),
    Term("combined_sewer", "flood", "b · [combined] · i_peak",
         "combined sewers carry sanitary flow and throttle at regulators: they back up sooner than a separate storm sewer",
         ("combined", "i_peak"), lambda c: _v(c, "combined") * _v(c, "i_peak")),
    Term("sewer_era", "flood", "b · max(0, 1970 − year_built) / 50",
         "older neighbourhoods have smaller, shallower pipes than today's standard (the model sizes every place alike)",
         ("year_built",), lambda c: np.maximum(0.0, 1970.0 - _v(c, "year_built")) / 50.0),
    Term("grate_bypass", "flood", "b · sqrt(S_up) · A_c / A_p",
         "grates on a grade take too little in the model (F21), so water sheds downhill into the sag: steep approaches "
         "over-fill the model's low points (expect negative b)", ("s_up", "a_contrib", "a_pond"),
         lambda c: np.sqrt(np.maximum(_v(c, "s_up"), 0.0)) * _v(c, "a_contrib") / np.maximum(_v(c, "a_pond"), 1.0)),
    Term("cell_closure", "flood", "b · [gap < cell]",
         "a passage narrower than the solver cell is closed (F12): a yard or alley that drains reads as a pond "
         "(expect negative b)", ("gap_m", "cell_m"), lambda c: (_v(c, "gap_m") < _v(c, "cell_m")).astype(float)),
    Term("outfall_tailwater", "flood", "b · max(0, η_tide − z_outfall)",
         "the outfall is under the tide or the river, so the pipe cannot empty; the model's free outfall drains",
         ("eta_tail", "z_outfall"), lambda c: np.maximum(0.0, _v(c, "eta_tail") - _v(c, "z_outfall"))),
    Term("antecedent_wet", "flood", "b · (API5 − API5_normal) · pervious",
         "the soil was wetter (or drier) than the 'normal' start the report runs use", ("api5", "api5_normal", "pervious"),
         lambda c: (_v(c, "api5") - _v(c, "api5_normal")) * _v(c, "pervious")),
    Term("leaf_clog", "flood", "b · [Oct-Nov] · canopy",
         "leaves block grates in autumn under street trees: inlets take less than their rating", ("autumn", "canopy"),
         lambda c: _v(c, "autumn") * _v(c, "canopy")),
    Term("inlet_density", "flood", "b · ln(spacing_model / spacing_real)",
         "the model places a grate every ~60 m; where real inlets are sparser (or mapped ones are known) the street "
         "holds more water", ("spacing_real", "spacing_model"),
         lambda c: np.log(np.maximum(_v(c, "spacing_real"), 5.0) / np.maximum(_v(c, "spacing_model"), 5.0))),
]

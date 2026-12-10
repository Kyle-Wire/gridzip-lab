"""Compound flooding terms (Protocol 38, 10 Dec 2026): domain terms for FloodSim's misses where rain, tide or surge and
a river act together. Written from the one-system sandbox (FloodSim benchmarks/compound/, FINDINGS F30-F33) and the
first tidal and street-ponding probes of 10 Dec 2026.

Residual convention is the library's: r = measured - model depth (m) at a sensor or mark, so a positive coefficient
means the real street stood deeper than the model. Every term reads named inputs from ctx and is skipped when they
are missing.

Sources opened: Kasaei, Orton, Ralston, Warner, "Pluvial and potential compound flooding in a coupled coastal modeling
framework: New York City during post-tropical Cyclone Ida (2021)", HESS 29, 2043-2058, 2025 (Jamaica Bay: one uniform
drain rate fitted at 13 mm/h against a ~44 mm/h design; RMSE 20 cm on high-water marks; rain peak moved onto high tide
adds flooding at the coast, e.g. Hamilton Beach; no backflow through outfalls modelled). Xu et al., "Combining
statistical and hydrodynamic models to assess compound flood hazards from rainfall and storm surge: a case study of
Shanghai", HESS 28, 3919-3930, 2024 (rain peaking ~2 h before the surge peak floods deepest; rain after the surge adds
nothing; a transition zone flooded by both). FloodSim benchmarks/FINDINGS.md F30-F33 and benchmarks/tidal/pathcheck.
"""
import numpy as np

from .engine import Term


def _v(c, k): return np.asarray(c[k], np.float64)


FLOOD_COMPOUND = [
    Term("tide_lock", "flood", "b · [η_tide > z_outfall] · P · A_c / A_p",
         "the outfall is under the tide while it rains, so the rain cannot leave: the pond takes the whole runoff volume. "
         "The model's off-site outlets fall freely (FINDINGS F31, tidal pathcheck), so it drains",
         ("eta_rain", "z_outfall", "p_model", "a_contrib", "a_pond"),
         lambda c: (_v(c, "eta_rain") > _v(c, "z_outfall")) * _v(c, "p_model") * _v(c, "a_contrib") / np.maximum(_v(c, "a_pond"), 1.0)),
    Term("drain_backflow", "flood", "b · max(0, η_peak − z_low) · [no surface path]",
         "a low street behind a crest floods only up the drain: the tide stands in it at the tide's level. Needs an "
         "outfall that feels the tide (shoreOutfalls) and honest books (localTail)", ("eta_peak", "z_low", "pocket"),
         lambda c: np.maximum(0.0, _v(c, "eta_peak") - _v(c, "z_low")) * _v(c, "pocket")),
    Term("peak_overlap", "flood", "b · max(0, 1 − |lag| / 6 h) · min(h_rain, h_tide)",
         "rain and tide peaks that coincide flood deeper than either alone (deepest with rain ~2 h before the surge, Xu "
         "2024); a run that replays them with a wrong lag misses it", ("lag_h", "h_rain_only", "h_tide_only"),
         lambda c: np.maximum(0.0, 1.0 - np.abs(_v(c, "lag_h")) / 6.0) * np.minimum(_v(c, "h_rain_only"), _v(c, "h_tide_only"))),
    Term("transition_zone", "flood", "b · min(h_rain, h_tide) / max(h_rain, h_tide)",
         "where both drivers wet the point alone, their sum is not the answer (the transition zone): 1 where they are "
         "equal, 0 where one acts alone", ("h_rain_only", "h_tide_only"),
         lambda c: np.minimum(_v(c, "h_rain_only"), _v(c, "h_tide_only")) / np.maximum(np.maximum(_v(c, "h_rain_only"), _v(c, "h_tide_only")), 0.01)),
    Term("drain_rate_cap", "flood", "b · max(0, i_peak − i_cap) · T_burst",
         "the real system takes far less than its design rate in bursts (13 mm/h fitted against 44 mm/h design, Kasaei "
         "2025): rain above the cap stays on the street", ("i_peak", "i_cap", "t_burst_h"),
         lambda c: np.maximum(0.0, _v(c, "i_peak") - _v(c, "i_cap")) * _v(c, "t_burst_h") / 1000.0),
    Term("river_tailwater", "flood", "b · max(0, η_river − z_outfall)",
         "the river at the outfall, not the tide, holds the drain (sandbox K8-K11): the model gives every stream "
         "outfall the one edge level", ("eta_river", "z_outfall"),
         lambda c: np.maximum(0.0, _v(c, "eta_river") - _v(c, "z_outfall"))),
    Term("offsite_trunk", "flood", "b · f_offsite · max(0, η_tide − z_trunk)",
         "pipes that leave the box end at a free outlet of unlimited capacity: the share of the drainage leaving that "
         "way never feels the tide", ("f_offsite", "eta_rain", "z_trunk"),
         lambda c: _v(c, "f_offsite") * np.maximum(0.0, _v(c, "eta_rain") - _v(c, "z_trunk"))),
    Term("edge_level_error", "flood", "b · (η_gauge − η_edge)",
         "the level put on the model's tide edge differs from the nearest gauge's at the peak (distance, datum, a "
         "clipped record): the error passes straight to tidal streets", ("eta_gauge", "eta_edge"),
         lambda c: _v(c, "eta_gauge") - _v(c, "eta_edge")),
    Term("wind_setup", "flood", "b · U² · F / (g · d)",
         "local wind setup across a bay's fetch is not in the box: the bay shore stands higher than the gauge",
         ("wind_ms", "fetch_m", "bay_depth_m"),
         lambda c: _v(c, "wind_ms") ** 2 * _v(c, "fetch_m") / (9.81 * np.maximum(_v(c, "bay_depth_m"), 0.5)) * 1e-6),
    Term("tidal_water_table", "flood", "b · max(0, 1 − (z − η_tide) / 1 m) · pervious",
         "near the shore the water table rides on the tide: ground within a metre of it takes no rain, and the model "
         "infiltrates as usual", ("z_ground", "eta_rain", "pervious"),
         lambda c: np.clip(1.0 - (_v(c, "z_ground") - _v(c, "eta_rain")), 0.0, 1.0) * _v(c, "pervious")),
    Term("startup_shock", "flood", "b · max(0, η_0 − z_outfall) · [t_peak < 1 h]",
         "a run that starts with the tide already over empty pipes overshoots in its first minutes (F33): early peaks "
         "read too deep in the model (expect negative b)", ("eta_start", "z_outfall", "early_peak"),
         lambda c: np.maximum(0.0, _v(c, "eta_start") - _v(c, "z_outfall")) * _v(c, "early_peak")),
]

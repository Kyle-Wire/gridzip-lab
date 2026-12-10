"""Tidal (sunny-day, high-tide) flooding terms (Protocol 32, 10 Dec 2026): domain terms for a flood model's misses at
street sensors that flood from the tide with no rain.

Residual convention is the library's: r = measured - model depth (m) at a street sensor on one high tide, so a
positive coefficient means the real street stood deeper than the model. Every term reads named inputs from ctx and is
skipped when they are missing.

Where the terms come from: the data-only triage of FloodNet NYC tidal sensors against NOAA CO-OPS gauges (FloodSim
benchmarks/tidal/FASTLOOP.md amendment A1: 14 sensors flood at a fixed harbor level and follow still water to about
1 in once the onset level is right), and FloodSim's own method notes (docs/METHODS.md: one external water level held
on the open-water edge cells, no wind setup or waves inside the box). The physics named is textbook tidal hydraulics
(a back bay's tide differs from the ocean gauge's in range and phase; flow through a restricted path fills a street
only while the harbor stands above it; wind stress sets a shallow bay up); no paper is cited because none was opened.
"""
import numpy as np

from .engine import Term


def _v(c, k): return np.asarray(c[k], np.float64)


FLOOD_TIDAL = [
    Term("onset_offset", "flood", "b · [wet or tide over the model's onset]",
         "the model starts flooding this street at the wrong harbor level: lidar ground at the sensor, the datum, or the "
         "gauge-to-site transfer is off by a constant (b metres; positive = the real street floods sooner)",
         ("near_onset",), lambda c: _v(c, "near_onset")),
    Term("bay_amplification", "flood", "b · max(0, η_hw − z_onset)",
         "street water rises faster (b > 0) or slower (b < 0) than the gauge above the onset: the back bay amplifies the "
         "ocean gauge's high water, or the path to the street throttles it", ("excess",), lambda c: _v(c, "excess")),
    Term("surge_share", "flood", "b · (η_obs − η_pred) at high water",
         "the non-tidal part of the level (wind and pressure set-up) reaches the site differently from the astronomical "
         "tide: a surge measured at the ocean gauge is not the surge in the bay", ("surge",), lambda c: _v(c, "surge")),
    Term("short_high_water", "flood", "b · excess / (1 + T_above / T_fill)",
         "the street fills through a restricted path (a pipe, a gap, a marsh edge) and the harbor stays above the onset "
         "too briefly to fill it: brief exceedances flood less than still water says (expect b < 0)",
         ("excess", "hours_above"), lambda c: _v(c, "excess") / (1.0 + _v(c, "hours_above") / 1.0)),
    Term("wind_setup", "flood", "b_E · U² sin θ + b_N · U² cos θ",
         "wind stress tilts the shallow bay between the gauge and the street; the model holds one level on its edges",
         ("wind_e2", "wind_n2"), lambda c: np.c_[_v(c, "wind_e2"), _v(c, "wind_n2")]),
    Term("carry_over", "flood", "b · [flooded on the previous high tide]",
         "water from the last tide had not drained (flap gates shut, saturated ground, ponded low points): the street "
         "starts this tide wet; the model starts each run dry", ("prev_flood",), lambda c: _v(c, "prev_flood")),
    Term("poor_low_water", "flood", "b · (η_low_before − mean low water)",
         "a high preceding low water leaves no time or head for the pipes and ground to drain between tides",
         ("prev_low_anom",), lambda c: _v(c, "prev_low_anom")),
    Term("spring_tide", "flood", "b · (η_pred_hw − MHW)",
         "the error follows the astronomical tide's size (springs against neaps): the bay's tidal range ratio, not its "
         "surge response, is what differs from the gauge", ("pred_anom",), lambda c: _v(c, "pred_anom")),
    Term("seasonal_level", "flood", "b_c cos(2π doy/365) + b_s sin(2π doy/365)",
         "a seasonal difference between gauge and site (water density, river flow into the bay, leaf-blocked pipes)",
         ("doy",), lambda c: np.c_[np.cos(2 * np.pi * _v(c, "doy") / 365.25), np.sin(2 * np.pi * _v(c, "doy") / 365.25)]),
    Term("drift", "flood", "b · years since the sensor was installed",
         "the offset moves with time: sensor zero drift, repaving, land movement, or sea-level rise the gauge shows and "
         "the street's reference does not", ("years",), lambda c: _v(c, "years")),
    Term("rain_before", "flood", "b · [rain in the 24 h before]",
         "rain on the day before left water on the street or in the pipes (the 'sunny-day' screen let it through)",
         ("rain_before",), lambda c: _v(c, "rain_before")),
    Term("phase_lag", "flood", "b · excess · lag_h",
         "high water arrives later at the site than at the gauge and is damped on the way (a long, shallow, frictional "
         "channel)", ("excess", "lag_h"), lambda c: _v(c, "excess") * _v(c, "lag_h")),
]

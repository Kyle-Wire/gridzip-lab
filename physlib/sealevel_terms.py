"""Sea-level terms (Protocol 36, 10 Dec 2026): what a tide gauge's high waters and flood days follow besides the mean sea.

FloodSim's sea-level scenarios hold the tidal edge at MHHW + rise: the tide is assumed to ride on the mean sea level
unchanged. These terms let the compressor say what that assumption misses at a gauge. Two residuals use them:
  range    a year's (MHHW - MSL) minus the gauge's base-window mean, m (zero if the assumption holds)
  days     log((measured flood days + 0.5) / (lifted-water prediction + 0.5)) for a year
Conventions: year is the calendar year; gt the gauge's great diurnal range (m); dmsl the year's mean sea level minus the
base-window mean (m); msl_var the year's mean sea level minus its own 9-year running mean (m); seas the standard
deviation of the year's monthly mean sea levels minus the gauge mean of that (m); estuary 1 for a gauge up a dredged
tidal river; thr_h the flood threshold's height above MHHW (m).

Sources (opened 10 Dec 2026): NOAA CO-OPS "Tidal Datums" and the monthly-mean product definitions
(tidesandcurrents.noaa.gov/datum_options.html); NOAA NOS CO-OPS 086, "Patterns and Projections of High Tide Flooding
Along the U.S. Coastline Using a Common Impact Threshold" (Sweet et al. 2018) for the flood-day method and the 18.6-year
nodal cycle in flood days; the 2022 Interagency Sea Level Rise Technical Report (Sweet et al. 2022), section 4, for
flood-frequency amplification by a level shift. The 18.61-year lunar nodal period is standard tidal theory
(its phase is fitted here, not assumed).
"""
import numpy as np

from .engine import Term

NODAL_YEARS = 18.61


def _v(c, k): return np.asarray(c[k], np.float64)
def _ph(c): return 2 * np.pi * _v(c, "year") / NODAL_YEARS


FLOOD_SEALEVEL = [
    Term("nodal_cycle", "sealevel", "gt · (b1 cos 2πt/18.61 + b2 sin 2πt/18.61)",
         "the tide range swings with the moon's 18.6-year nodal cycle: an astronomical swing, known in advance, not a trend",
         ("year", "gt"), lambda c: np.c_[_v(c, "gt") * np.cos(_ph(c)), _v(c, "gt") * np.sin(_ph(c))], group="astronomy"),
    Term("depth_gain", "sealevel", "b · gt · Δmsl",
         "the tide range grows (or shrinks) as the sea deepens: the tide itself responds to sea-level rise, so high water "
         "rises faster (or slower) than the mean", ("gt", "dmsl"), lambda c: _v(c, "gt") * _v(c, "dmsl"), group="rise"),
    Term("estuary_depth_gain", "sealevel", "b · estuary · Δmsl",
         "the range grows with the sea only at gauges up a tidal river: less friction in a deeper channel", ("estuary", "dmsl"),
         lambda c: _v(c, "estuary") * _v(c, "dmsl"), group="rise"),
    Term("secular_range", "sealevel", "b · gt · (t − 1992) / 100",
         "the range drifts with time whatever the sea does: channel deepening, harbour works, or a slow instrument change",
         ("year", "gt"), lambda c: _v(c, "gt") * (_v(c, "year") - 1992.0) / 100.0, group="drift"),
    Term("estuary_secular", "sealevel", "b · estuary · (t − 1992) / 100",
         "the range drifts with time only at river gauges: dredging history rather than sea level", ("year", "estuary"),
         lambda c: _v(c, "estuary") * (_v(c, "year") - 1992.0) / 100.0, group="drift"),
    Term("sea_year", "sealevel", "b · (msl − 9-yr running mean)",
         "a year when the sea stands high (river flow, wind, ocean currents, El Niño) has a different range or more floods "
         "than its mean level alone gives", ("msl_var",), lambda c: _v(c, "msl_var")),
    Term("seasonal_swing", "sealevel", "b · (σ of monthly msl − its gauge mean)",
         "a year with a bigger seasonal swing in sea level puts more days over the line than its annual mean says",
         ("seas",), lambda c: _v(c, "seas")),
    Term("range_growth", "sealevel", "b · (range − base range) / thr_h",
         "flood days follow the growth of the tide range, as a share of the threshold's height above high water",
         ("range_anom", "thr_h"), lambda c: _v(c, "range_anom") / np.maximum(_v(c, "thr_h"), 0.05)),
    Term("big_shift", "sealevel", "b · Δmsl / thr_h",
         "the bigger the rise since the base years (against the threshold's height), the more the lifted-water count is "
         "off: the old tides' tail is the wrong shape for the new level", ("dmsl", "thr_h"),
         lambda c: _v(c, "dmsl") / np.maximum(_v(c, "thr_h"), 0.05)),
    Term("rare_floor", "sealevel", "b · 1 / (pred + 1)",
         "where floods are rare the count is a few storms, not tides: chance, not a method error", ("pred",),
         lambda c: 1.0 / (_v(c, "pred") + 1.0)),
]


# ---- Protocol 43 (10 Dec 2026): what a short sea-level forecast misses -------------------------------------------------
# Residual: measured mean sea of the five years after an origin year minus the forecast "sea measured over the last N
# years, carried forward on NOAA's Intermediate curve" (FloodSim slrMeasured), m. Conventions: year is the target's
# middle year; gt the great diurnal range (m); lead the years from the anchor window's middle to the target;
# anom the anchor window's mean minus the gauge's own 30-year trend line at the window's middle (m); last the origin
# year's mean sea minus the anchor window's mean (m); own_rate the gauge's 30-year linear trend to the origin (m/yr);
# scen_rate the scenario's mean rate from anchor to target (m/yr); rate10 the gauge's last-10-year trend (m/yr).
# Sources as above; Sweet et al. 2022 section 2 for observed-trend extrapolations against the scenarios.
FLOOD_SEALEVEL_FORECAST = [
    FLOOD_SEALEVEL[0],   # nodal_cycle: the 18.6-year swing also moves annual mean levels a little
    Term("anchor_high", "sealevel", "b · anom",
         "the anchor years stood high (or low) against the gauge's long trend and the sea falls back toward it: the "
         "window is too short to average out ocean and weather swings", ("anom",), lambda c: _v(c, "anom"), group="window"),
    Term("last_year", "sealevel", "b · last",
         "the newest year stands above the window's mean and the sea keeps that step: the window is too long and lags",
         ("last",), lambda c: _v(c, "last"), group="window"),
    Term("own_trend", "sealevel", "b · (own_rate − scen_rate) · lead",
         "the gauge's own 30-year trend carries the sea forward better than the scenario's curve does",
         ("own_rate", "scen_rate", "lead"), lambda c: (_v(c, "own_rate") - _v(c, "scen_rate")) * _v(c, "lead"), group="carry"),
    Term("recent_accel", "sealevel", "b · (rate10 − own_rate) · lead",
         "the last ten years rose faster (or slower) than the long trend and that pace continues",
         ("rate10", "own_rate", "lead"), lambda c: (_v(c, "rate10") - _v(c, "own_rate")) * _v(c, "lead"), group="carry"),
    Term("lead_drift", "sealevel", "b · lead",
         "the miss grows with the years carried, the same at every gauge: the scenario's near-term rate is off overall",
         ("lead",), lambda c: _v(c, "lead"), group="carry"),
]

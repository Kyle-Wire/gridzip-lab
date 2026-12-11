"""Storm surge terms (Protocol 33, 10 Dec 2026): domain terms for the miss between a tide gauge's peak and the water
that stood at a high-water mark in a surge, and later for FloodSim's own misses at those marks (FloodSim
benchmarks/surge/FASTLOOP.md). FloodSim holds the gauge's level on its tidal edge cells: it has no wind setup inside
its box, no waves and no breach (FloodSim docs/METHODS.md, coastal limits), so what the gauge peak misses the model
inherits.

Residual convention is the library's: r = measured - model water level (m) at a mark, so a positive coefficient means
the real water stood higher. Every term reads named inputs from ctx and is skipped when they are missing.

Sources opened: NOAA CO-OPS verified 6-minute water levels, 28-31 Oct 2012 (Sandy Hook 8531680 stops 23:36 UTC 29 Oct
on its highest reading; The Battery 3.44 m NAVD88 at 01:24 UTC 30 Oct; Kings Point 3.08 m; Bridgeport 2.84 m; New
London 1.88 m; Atlantic City 1.92 m); USGS Short-Term Network Sandy marks (api.waterdata.usgs.gov/stnservices: 902
coastal marks with type, quality, waterbody and description); FloodSim src/history.js and src/compound.js.
The wave, funnel and back-bay terms are textbook coastal hydraulics written from first principles here (wave setup and
run-up ride on the still water; a narrowing sound raises a long wave; an inlet throttles a bay): no paper is cited
for them because none was opened for this note.
"""
import numpy as np

from .engine import Term


def _v(c, k): return np.asarray(c[k], np.float64)


FLOOD_SURGE = [
    Term("gauge_gradient", "flood", "b · (η₂ − η₁) · d₁ / (d₁ + d₂)",
         "the surge peak differs between neighbouring gauges and the site lies between them: the nearest gauge alone "
         "is the wrong edge level (b near 1 says blend the two nearest gauges by distance)",
         ("eta1", "eta2", "d1", "d2"),
         lambda c: (_v(c, "eta2") - _v(c, "eta1")) * _v(c, "d1") / np.maximum(_v(c, "d1") + _v(c, "d2"), 1e-6)),
    Term("gauge_distance", "flood", "b · d₁",
         "the further from the gauge, the more the mark sits above (or below) its peak: a one-sided drift with "
         "distance means setup the gauge never saw", ("d1",), lambda c: _v(c, "d1") / 10.0),
    Term("open_coast_waves", "flood", "b · [open ocean]",
         "on the open coast breaking waves pile water against the shore (wave setup) on top of the still surge the "
         "gauge reads in its sheltered well; the model has no waves", ("open",), lambda c: _v(c, "open")),
    Term("wave_runup_debris", "flood", "b · [open ocean] · [debris line]",
         "a debris line on an exposed shore records the uprush of waves, not the still water: it is not something a "
         "still-water model should match, so score those marks apart", ("open", "debris"),
         lambda c: _v(c, "open") * _v(c, "debris")),
    Term("indoor_stilling", "flood", "b · [mark indoors]",
         "a line inside a building is stilled water (no waves, sometimes lagged by doors and walls): lower than a "
         "mark outside on the same block (expect negative b on an exposed coast)", ("indoors",), lambda c: _v(c, "indoors")),
    Term("back_bay_throttle", "flood", "b · [bay behind a barrier] ",
         "an inlet passes only so much water in the hours the ocean is high: a bay behind a barrier island peaks "
         "lower and later than the ocean-side gauge (expect negative b), or higher where wind piles the bay on one shore",
         ("backbay",), lambda c: _v(c, "backbay")),
    Term("tidal_river", "flood", "b · [tidal river or creek] · d₁",
         "up a tidal river the surge wave is damped by friction or raised by the river's own flow and by narrowing "
         "banks; the gauge's level is carried up unchanged", ("river", "d1"), lambda c: _v(c, "river") * _v(c, "d1") / 10.0),
    Term("sound_funnel", "flood", "b · [sound] · (x_head − x) / L",
         "a long wave running into a narrowing, shoaling sound grows toward its head (western Long Island Sound): "
         "marks nearer the head stand above a gauge further out", ("sound", "head_frac"),
         lambda c: _v(c, "sound") * _v(c, "head_frac")),
    Term("onshore_wind_side", "flood", "b · [right of the track] · exp(−d_landfall / 150 km)",
         "onshore wind to the right of the storm's track sets the water up against the coast beyond what a gauge in "
         "a harbour mouth reads; FloodSim has no wind stress in its box", ("right_of_track", "d_landfall"),
         lambda c: _v(c, "right_of_track") * np.exp(-_v(c, "d_landfall") / 150.0)),
    Term("gauge_clipped", "flood", "b · [nearest gauge stopped before its peak]",
         "the gauge failed on the rising limb and the replay holds its last reading (Sandy Hook, Sandy): the edge "
         "level is short by whatever came after", ("clipped",), lambda c: _v(c, "clipped")),
    Term("poor_mark", "flood", "b · [quality fair or poor]",
         "a bookkeeping term: marks surveyed to ±0.2 ft or worse, or read from a smeared line; a non-zero mean says "
         "the poor marks are biased, not just noisy", ("poor",), lambda c: _v(c, "poor")),
    Term("reanalysis_reach", "flood", "b · d_node",
         "the regional reanalysis (NOAA CORA, ~500 m at the coast) has no node up a creek or behind a marsh: the "
         "further the mark is from its nearest reanalysis node, the less the reanalysis shape says about it",
         ("cora_km",), lambda c: _v(c, "cora_km")),
    Term("unseen_gauge_zone", "flood", "b · [nearest gauge by position stopped before its peak]",
         "a reanalysis that assimilates gauges is pulled toward a dead gauge's truncated record or has nothing to "
         "pull on: its peak is short around that gauge (Raritan Bay and Sandy Hook, Sandy)", ("dead_zone",),
         lambda c: _v(c, "dead_zone")),
    Term("reanalysis_lift", "flood", "b · (ζ_site − ζ_gauge)",
         "a coefficient away from 0 on the lift already applied says the reanalysis under- or over-states the "
         "difference between gauge and site (b > 0: it is too timid)", ("lift",), lambda c: _v(c, "lift")),
]

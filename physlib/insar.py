"""InSAR rate-field terms for the physics compressor (PROTOCOL-13), reusable on any InSAR stack.

Target: a per-point LOS rate on ground whose true rate is known (stable ground, or GNSS-tied), or a rate error.
ctx keys (all (n,) arrays): coherence (temporal coherence 0-1), ps_share (share of PS pixels in the cell),
amp_disp (amplitude dispersion), outside_comp (share of interferograms outside the unwrapping component),
closure_amb (ln(1 + closure triplets with a non-zero ambiguity)), jumps (date-to-date steps > lambda/4),
height (DEM height, m), incidence (deg), ref_dist (km to the reference), east, north (km), annual_amp (mm).
Written fresh for SPARC / gridzip-lab.
"""
from __future__ import annotations

import numpy as np

from .engine import Term


def _c(a): a = np.asarray(a, np.float64); return a - a.mean()


def _t(name, formula, meaning, key, group=None):
    return Term(name, "ground_m2", formula, meaning, (key,), (lambda k: lambda c: _c(c[k]))(key), group=group)


INSAR_RATE = [
    _t("coherence", "b · temporal coherence", "noisier (low-coherence) cells carry a rate bias", "coherence", "quality"),
    _t("ps_share", "b · PS share of the cell", "distributed scatterers (phase-linked) and PS disagree in rate", "ps_share"),
    _t("amp_disp", "b · amplitude dispersion", "unstable scatterers carry a rate bias", "amp_disp"),
    _t("outside_comp", "b · share of ifgrams outside snaphu's component", "unwrapping islands", "outside_comp", "unwrap"),
    _t("closure_amb", "b · ln(1 + closure triplets with a non-zero ambiguity)", "unwrapping errors (closure)", "closure_amb", "unwrap"),
    _t("jumps", "b · number of >λ/4 date-to-date jumps", "cycle slips left in the series", "jumps", "unwrap"),
    _t("height", "b · DEM height", "stratified troposphere or DEM error left in the rate", "height"),
    _t("incidence", "b · incidence angle", "a look-geometry term (range ramp)", "incidence"),
    _t("ref_dist", "b · distance to the reference cell", "error grows away from the reference", "ref_dist"),
    Term("ramp", "ground_m2", "b1 · east + b2 · north", "a long-wavelength tilt (orbit, ionosphere, troposphere)", ("east", "north"),
         lambda c: np.column_stack([_c(c["east"]), _c(c["north"])]), group="ramp"),
    Term("ramp2", "ground_m2", "quadratic in east, north", "a long-wavelength bowl (troposphere, ionosphere)", ("east", "north"),
         lambda c: np.column_stack([_c(c["east"]), _c(c["north"]), _c(c["east"] ** 2), _c(c["north"] ** 2), _c(c["east"] * c["north"])]), group="ramp"),
    _t("annual_amp", "b · annual amplitude", "seasonal ground (soil moisture) leaks into the rate", "annual_amp"),
]

# Fading-signal term (PROTOCOL-13 A5): ctx key "sawtooth" = the point's amplitude on the scene's per-ministack ramp
# pattern, fitted after the point's own [1, t, sin, cos] fit (see sawtooth_amplitude). Not in INSAR_RATE by default,
# because it needs the series.
SAWTOOTH = _t("sawtooth", "b · a_saw,  a_saw = point's amplitude on the scene ministack-ramp pattern",
              "fading-signal bias of phase-linked short-baseline stacks: a rate bias that scales with the sawtooth", "sawtooth", "fading")


def sawtooth_amplitude(Y, t, ministack, ref_rows=None):
    """Y: points x dates (mm), t: years, ministack: (dates,) ints. Returns (amplitude per point, pattern P)."""
    X = np.column_stack([np.ones_like(t), t, np.sin(2 * np.pi * t), np.cos(2 * np.pi * t)])
    beta, *_ = np.linalg.lstsq(X, Y.T, rcond=None); R = Y.T - X @ beta            # dates x points
    med = np.median(R if ref_rows is None else R[:, ref_rows], axis=1)
    P = np.zeros_like(t)
    for k in np.unique(ministack):
        m = ministack == k
        if m.sum() < 2: continue
        A = np.column_stack([np.ones(m.sum()), t[m]]); b, *_ = np.linalg.lstsq(A, med[m], rcond=None)
        P[m] = t[m] * b[1] - (t[m] * b[1]).mean()
    P = P - X @ np.linalg.lstsq(X, P, rcond=None)[0]
    amp = (P @ R) / (P @ P)
    return amp, P




# GNSS-side terms for station-pair checks (PROTOCOL-20 part G). Target: pair error e_ab = radar double difference minus
# GNSS double difference. OPERA DISP-S1 VA1 corrects GNSS "for step anomalies such as those associated with antenna
# changes" (arXiv:2511.12051); A6 (NETP) showed a deep-anchored monument follows its anchor, not the ground surface.
# ctx keys (per pair): s_a, s_b (station index), steps_a/b (equipment or antenna changes in the window), span_a/b (years
# of GNSS), mount_a/b (1 = building or deep-anchored mount, 0 = ground monument), km (pair distance).
INSAR_GNSS = [
    Term("station_offset", "ground_pairs", "s_a − s_b", "a station-side rate error (monument, antenna change, local motion "
         "the 200 m radar cell does not share)", ("s_a", "s_b"),
         lambda c: (lambda S: (np.eye(S)[np.asarray(c["s_a"], int)] - np.eye(S)[np.asarray(c["s_b"], int)])[:, 1:])(int(max(np.max(c["s_a"]), np.max(c["s_b"])) + 1))),
    Term("gnss_steps", "ground_pairs", "b · (steps_a − steps_b)", "uncorrected equipment or antenna steps", ("steps_a", "steps_b"),
         lambda c: np.asarray(c["steps_a"], float) - np.asarray(c["steps_b"], float)),
    Term("gnss_span", "ground_pairs", "b · (1/span_a − 1/span_b)", "short GNSS records carry larger rate error (coloured noise)",
         ("span_a", "span_b"), lambda c: 1 / np.asarray(c["span_a"], float) - 1 / np.asarray(c["span_b"], float)),
    Term("mount", "ground_pairs", "b · (mount_a − mount_b)", "building or deep-anchored mounts do not follow the ground surface",
         ("mount_a", "mount_b"), lambda c: np.asarray(c["mount_a"], float) - np.asarray(c["mount_b"], float)),
    Term("pair_distance", "ground_pairs", "b · km · sign", "a radar-side error growing with distance (troposphere, ramp)", ("km",),
         lambda c: np.asarray(c["km"], float)),
    # PROTOCOL-13 part K (San Francisco): a wrong bridge between unwrapped pieces is one integer-cycle offset per
    # piece per interferogram, so in rates it is one constant per piece (Yunjun et al. 2019 Sec. 3.1). piece_a/b are
    # the connected-component labels of the two stations, 0 = the reference's piece. Not identifiable where a piece
    # holds a single station (then it equals that station's offset).
    Term("bridge", "ground_pairs", "p_a − p_b", "a bridging (unwrapping) error between water-split pieces: one rate "
         "offset per piece", ("piece_a", "piece_b"),
         lambda c: (lambda S: (np.eye(S)[np.asarray(c["piece_a"], int)] - np.eye(S)[np.asarray(c["piece_b"], int)])[:, 1:])(int(max(np.max(c["piece_a"]), np.max(c["piece_b"])) + 1))),
]


# Station-level terms (PROTOCOL-26, ground cycle 1 triage). Target: a station's miss, radar minus GNSS rate, centred on
# its site (piece). ctx keys per station: gnss_gap, gnss_noise, radar_noise, ring_sd, ring_contrast, ring_signed, low_coh,
# resid_annual, ref_km, mount, saw, stat_gap, decoy_noise. See physics/ground_triage26.py for how each is computed.
def _ts(name, formula, meaning, key):
    return Term(name, "ground_station", formula, meaning, (key,), (lambda k: lambda c: np.asarray(c[k], float) - np.mean(c[k]))(key))


INSAR_STATION_MAG = [
    _ts("gnss_gap", "b · (1 - GNSS date share)", "short or gappy GNSS records carry rate error", "gnss_gap"),
    _ts("gnss_noise", "b · GNSS scatter about line + annual", "noisy station (monument, multipath)", "gnss_noise"),
    _ts("radar_noise", "b · 200 m radar scatter", "noisy radar at the station", "radar_noise"),
    _ts("ring_sd", "b · spread of point rates within 200 m", "mixed ground under the 200 m mean", "ring_sd"),
    _ts("ring_contrast", "b · |200 m mean - 0.2-1 km annulus|", "the station's spot moves unlike its neighbourhood (representativeness)", "ring_contrast"),
    _ts("low_coh", "b · (1 - coherence within 200 m)", "low-quality radar at the station", "low_coh"),
    _ts("resid_annual", "b · annual amplitude of radar - GNSS", "seasonal mismatch (thermal or building mount, soil)", "resid_annual"),
    _ts("ref_km", "b · km to the reference", "error grows away from the reference", "ref_km"),
    _ts("mount", "b · building / deep-anchored mount", "the antenna does not follow the ground surface", "mount"),
    _ts("stat_gap", "b · |harness 100 m median rate - 200 m mean rate|", "the station's reading depends on how the radar is sampled", "stat_gap"),
    _ts("decoy_noise", "b · random column", "decoy: should never win", "decoy_noise"),
]
INSAR_STATION_SIGNED = [
    _ts("ring_signed", "b · (200 m mean - annulus mean)", "station spot vs neighbourhood, signed", "ring_signed"),
    _ts("saw", "b · sawtooth coefficient of radar - GNSS", "fading-signal (ministack) bias at the station", "saw"),
    _ts("decoy_noise", "b · random column", "decoy: should never win", "decoy_noise"),
]



"""Protocol 39: street-sensor sun (radiation shield) correction for scoring. Off by default.
X = S / (rho cp T U) (Nakamura & Mahrt, AMS P6.5); L = S through a 3 h exponential lag (stored heat, kept).
Per sensor, on departures d from the network hourly mean (model - obs), fit on `fit` rows:
    d = a_day + a_night + c . X + k . L
then remove only c . X minus its hourly mean over the network, so the network mean is untouched and lagged (real) sunlit warmth stays."""
import numpy as np, pandas as pd

RHO, CP = 1.2, 1005.0


def drivers(S, U, T):
    """S W/m2, U m/s, T K (arrays on the same hourly index). Returns X (scaled by 1000 for nicer coefficients), L kW/m2."""
    S = np.nan_to_num(np.asarray(S, float)); U = np.maximum(np.asarray(U, float), 0.5); T = np.asarray(T, float)
    X = 1000.0 * S / (RHO * CP * T * U)
    a = 1.0 - np.exp(-1.0 / 3.0); L = np.zeros_like(S); acc = 0.0
    for i, s in enumerate(S / 1000.0): acc = acc + a * (s - acc); L[i] = acc
    return X, L


def correct(dep, X, L, fit, shield=True, min_n=200):
    """dep: DataFrame (hours x sensors) of departures from the network hourly mean. fit: bool array of rows to fit on.
    Returns (corrected DataFrame, coefficients DataFrame). shield=False returns dep unchanged (bit-identical)."""
    if not shield: return dep, pd.DataFrame()
    day = X > 0
    co = {}
    for s in dep.columns:
        d = dep[s].values; ok = np.isfinite(d) & fit
        if ok.sum() < min_n: continue
        A = np.column_stack([day, ~day, X, L]).astype(float)[ok]
        b = np.linalg.lstsq(A, d[ok], rcond=None)[0]; co[s] = dict(c=b[2], k=b[3])
    C = pd.DataFrame(co).T
    if C.empty: return dep, C
    # remove c_i . X, then put back its hourly mean over the sensors present that hour (A1: exact zero change to
    # the network mean; the first draft used the median c, which moved the mean by (mean c - median c) . X)
    corr = pd.DataFrame({s: C.at[s, "c"] * X for s in C.index}, index=dep.index).where(dep[C.index].notna())
    corr = corr.sub(corr.mean(axis=1), axis=0)
    out = dep.copy(); out[C.index] = dep[C.index] - corr
    return out, C

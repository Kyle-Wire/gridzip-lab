"""A Bernoulli code for 0/1 readings (house lost or not): the compressor's two-part MDL with residual bits from a
logistic model instead of a Gaussian, for PROTOCOL-FIRE house-loss searches (A39 found the Gaussian code's robust sd
collapsing on 0/1 residuals).

Model: logit P(y = 1) = offset + c_group + sum_j b_j x_j, with x_j a term's centred column (engine.assemble) and one
constant per group (fire). Code length of a formula, in bits:
  structure   engine.structure_bits (same library penalty as the Gaussian search; the group constants are part of
              every formula and cost the same everywhere).
  parameters  0.5 log2(n) + 2 per fitted coefficient (the engine's approx_bits rule), constants included.
  residuals   sum over readings of -log2 P(y_i) under the fitted model (an arithmetic coder reaches it within 2 bits).
Search: beam over sparse formulas (as engine.search), then backward elimination on the winner.
Written fresh for SPARC / gridzip-lab.
"""
from __future__ import annotations

import math

import numpy as np

from . import engine as E

LN2 = math.log(2.0)


def _lg(z): return 1.0 / (1.0 + np.exp(-z))


def nll_bits(y, eta):
    """Sum of -log2 P(y | eta) for Bernoulli readings, computed stably."""
    return float(np.sum(np.logaddexp(0.0, eta) - y * eta) / LN2)


def _design(built, rows, groups, ng):
    D = np.zeros((len(rows), ng)); D[np.arange(len(rows)), groups[rows]] = 1.0
    cols = [b.cols[rows] for b in built]
    return np.hstack([D] + cols) if cols else D


def logit_fit(X, y, off, ridge=1e-6, it=100):
    """Newton IRLS with step halving; returns coefficients."""
    def ll(b):
        eta = off + X @ b; return float(np.sum(y * eta - np.logaddexp(0.0, eta)) - 0.5 * ridge * b @ b)
    b = np.zeros(X.shape[1]); cur = ll(b)
    for _ in range(it):
        p = _lg(off + X @ b); w = np.maximum(p * (1 - p), 1e-9)
        H = X.T @ (X * w[:, None]) + ridge * np.eye(X.shape[1]); st = np.linalg.solve(H, X.T @ (y - p) - ridge * b); t = 1.0
        while t > 1e-6:
            new = ll(b + t * st)
            if new >= cur - 1e-12: break
            t *= 0.5
        b = b + t * st; done = abs(new - cur) < 1e-10 * (1 + abs(cur)); cur = new
        if done or np.max(np.abs(t * st)) < 1e-9: break
    return b


def score(built, y, off, groups, L, rows=None):
    rows = np.arange(len(y)) if rows is None else np.asarray(rows); ng = int(groups.max()) + 1
    X = _design(built, rows, groups, ng); keep = X.std(0) > 0; keep[:ng] = X[:, :ng].sum(0) > 0
    X = X[:, keep]; b = logit_fit(X, y[rows], off[rows]); eta = off[rows] + X @ b
    k = X.shape[1]; n = len(rows); rb = nll_bits(y[rows], eta); pb = k * (0.5 * math.log2(n) + 2.0); sb = E.structure_bits(built, L)
    coef = {}; j = int(keep[:ng].sum())
    for bb in built:
        coef[bb.name] = float(b[j]); j += 1
    return dict(terms=[bb.name for bb in built], total_bits=sb + pb + rb, residual_bits=rb, param_bits=pb, structure_bits=sb,
                bits_per_reading=(sb + pb + rb) / n, coef=coef, n=n)


def search(built, y, off, groups, L=None, rows=None, max_terms=5, beam=4):
    L = L if L is not None else E.library_info(built); memo = {}

    def S(state):
        key = tuple(sorted(state))
        if key not in memo:
            memo[key] = score([built[i] for i in key], y, off, groups, L, rows)
        return memo[key]
    front = [()]; S(())
    for _ in range(max_terms):
        cand = {tuple(sorted(s + (i,))) for s in front for i in range(len(built)) if i not in s}
        if not cand: break
        ranked = sorted(cand, key=lambda s: S(s)["total_bits"]); front = ranked[:beam]
    best = min(memo, key=lambda s: memo[s]["total_bits"])
    changed = True                                                    # backward elimination
    while changed and best:
        changed = False
        for i in best:
            s = tuple(x for x in best if x != i)
            if S(s)["total_bits"] < S(best)["total_bits"] - 1e-9: best, changed = s, True; break
    ranked = sorted(memo.values(), key=lambda r: r["total_bits"])
    return S(best), ranked, len(memo)


def holdout(built, terms, y, off, groups, train, test):
    """Fit on train rows (one constant per training group); test rows get the mean of those constants.
    Bits per test reading with the formula and with constants only."""
    by = {b.name: b for b in built}; out = []
    for names in (terms, []):
        bb = [by[t] for t in names]; ng = int(groups.max()) + 1
        X = _design(bb, train, groups, ng); used = X[:, :ng].sum(0) > 0; X = np.hstack([X[:, :ng][:, used], X[:, ng:]])
        b = logit_fit(X, y[train], off[train]); c = float(np.mean(b[:used.sum()])); beta = b[used.sum():]
        Z = np.column_stack([by[t].cols[test] for t in names]) if names else np.zeros((len(test), 0))
        out.append(nll_bits(y[test], off[test] + c + Z @ beta) / len(test))
    return {"formula_bpr": out[0], "constants_bpr": out[1], "transfers": out[0] < out[1]}

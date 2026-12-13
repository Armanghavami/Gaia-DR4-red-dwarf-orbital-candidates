"""Circular-orbit period search (Section 4): linear least squares at 1,020 trial periods (10-3,000 d, frequency step
1/(5 T) with T = 5.6 yr), F-test for the four orbit parameters, corrected for the number of independent periods."""
import numpy as np
from epoch import lsq
T_SPAN_D = 5.6 * 365.25
FREQS = np.arange(1 / 3000., 1 / 10., 1 / (5 * T_SPAN_D)); PERIODS_D = 1 / FREQS
N_EFF = 205      # independent periods: frequency range x data span (the grid is oversampled five times); see paper

def periodogram(q, base, e):
    """chi2 of base + circular orbit (photocentre x, y; cos and sin) at every trial period (normal equations, all periods at once)"""
    w = 1 / e; y = q['w'] * w; B = base * w[:, None]; Pyr = PERIODS_D / 365.25
    ph = 2 * np.pi * q['t'][None, :] / Pyr[:, None]; cs, sn = np.cos(ph), np.sin(ph)
    S = np.stack([q['s'] * cs, q['s'] * sn, q['c'] * cs, q['c'] * sn], -1) * w[None, :, None]
    nf = len(Pyr); k = B.shape[1]
    X = np.concatenate([np.broadcast_to(B, (nf,) + B.shape), S], -1)
    M = np.einsum('fni,fnj->fij', X, X); b = np.einsum('fni,n->fi', X, y)
    M += np.eye(k + 4)[None] * 1e-12 * np.trace(M, axis1=1, axis2=2)[:, None, None]
    sol = np.linalg.solve(M, b[..., None])[..., 0]
    return y @ y - np.einsum('fi,fi->f', b, sol)

def log10_fap(chi2_base, chi2_orbit, n, n_base, n_eff=N_EFF):
    """exact F-test tail for 4 extra parameters, times n_eff"""
    d2 = n - n_base - 4; f = ((chi2_base - chi2_orbit) / 4) / (chi2_orbit / d2); x = d2 / (d2 + 4 * f)
    return ((d2 / 2) * np.log(x) + np.log1p((d2 / 2) * (1 - x)) + np.log(n_eff)) / np.log(10)

def search(q, base, e=None):
    """best trial period (d) and its log10 false-alarm probability"""
    e = q['e'] if e is None else e
    c0 = lsq(base, q['w'], e)[2]; p = periodogram(q, base, e); i = int(np.argmin(p))
    return PERIODS_D[i], log10_fap(c0, p[i], len(q['t']), base.shape[1])

def log10_p_single(chi2_base, chi2_orbit, n, n_base):
    """single-period F-test tail probability (log10), without the trial factor"""
    return log10_fap(chi2_base, chi2_orbit, n, n_base, n_eff=1)

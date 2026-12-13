"""Per-transit means of Gaia DR4 epoch astrometry and the along-scan design matrices used in the paper.

Input arrays have shape (n_transits, 10) for per-CCD fields (SM first, then AF1-AF9), as in the DR4 epoch astrometry table,
and shape (n_transits,) for per-transit fields. Times are converted to years from J2017.5 (TCB)."""
import numpy as np
NS_PER_YEAR = 365.25 * 86400e9

def transit_means(obs_time_tcb, centroid_pos_al, centroid_pos_error_al, used_by_agis_al, colour_factor_al,
                  scan_pos_angle, parallax_factor_al, agis_source_excess_noise=None, agis_weights=False):
    """Inverse-variance mean of the CCDs used by AGIS in each transit.
    Error of the mean = 1/sqrt(sum of weights), multiplied by sqrt(chi2/(n-1)) of the CCDs about the mean when that is > 1.
    agis_weights=True adds agis_source_excess_noise in quadrature to every CCD error first (the exact per-CCD AGIS weight 1/(sigma^2 + eps^2))."""
    t = obs_time_tcb.astype(float); w = centroid_pos_al; e = centroid_pos_error_al.astype(float)
    if agis_weights:
        e = np.sqrt(e**2 + float(agis_source_excess_noise)**2)
    ok = np.isfinite(w) & np.isfinite(e) & np.isfinite(t) & (e > 0) & (used_by_agis_al == 1)
    cf = np.where(np.isfinite(colour_factor_al), colour_factor_al, 0.0)
    out = {k: [] for k in ('t', 'w', 'e', 's', 'c', 'pf', 'cf', 'n')}
    for i in range(len(t)):
        m = ok[i]
        if not m.any():
            continue
        wt = 1 / e[i, m]**2; W = wt.sum(); mean = lambda x: np.sum(wt * x) / W
        wm = mean(w[i, m]); n = int(m.sum())
        chi = np.sum(wt * (w[i, m] - wm)**2) / max(n - 1, 1)
        psi = np.deg2rad(scan_pos_angle[i]) if np.ndim(scan_pos_angle) == 1 else np.deg2rad(mean(scan_pos_angle[i, m]))
        out['t'].append(mean(t[i, m]) / NS_PER_YEAR + 2010.0 - 2017.5); out['w'].append(wm)
        out['e'].append(np.sqrt(max(chi, 1.0) / W)); out['s'].append(np.sin(psi)); out['c'].append(np.cos(psi))
        out['pf'].append(parallax_factor_al[i]); out['cf'].append(mean(cf[i, m])); out['n'].append(n)
    return {k: np.array(v) for k, v in out.items()}

def design5(q):
    return np.c_[q['s'], q['c'], q['pf'], q['s'] * q['t'], q['c'] * q['t']]

def design7(q):
    """five astrometric parameters plus a constant acceleration (seven parameters)"""
    return np.c_[design5(q), 0.5 * q['s'] * q['t']**2, 0.5 * q['c'] * q['t']**2]

def colour_terms(q):
    """colour factor in the three time spans (one free coefficient each); t in years from 2017.5"""
    cf, t = q['cf'], q['t']
    return np.c_[cf * (t < -1.5), cf * ((t >= -1.5) & (t < 1.0)), cf * (t >= 1.0)]

def scan_terms(q):
    """odd harmonics of the scan angle: sin/cos of 3 psi and 5 psi"""
    psi = np.arctan2(q['s'], q['c'])
    return np.c_[np.sin(3 * psi), np.cos(3 * psi), np.sin(5 * psi), np.cos(5 * psi)]

def lsq(A, y, e):
    Aw = A / e[:, None]; x, *_ = np.linalg.lstsq(Aw, y / e, rcond=None); r = y - A @ x
    return x, r, float(np.sum((r / e)**2))

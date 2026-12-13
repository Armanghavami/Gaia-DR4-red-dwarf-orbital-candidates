"""Table 1b and Section 3.2: the Table 1 test with Gaia's full AGIS weights. Each CCD gets sigma_tot^2 =
centroid_pos_error_al^2 + eps^2 (eps = agis_source_excess_noise of the epoch table), so a transit mean of n CCDs gets
variance e^2 + eps^2/n (W1). W2 is the extreme check in which eps is fully shared by the CCDs of a transit (e^2 + eps^2).
No correction is applied; 'free colour' adds the three colour columns with free coefficients."""
import numpy as np, pandas as pd
from common import load, stars, design7, colour_terms, lsq, OUT
S = stars(); D = pd.read_csv(OUT + '/search_primary.csv').set_index('source_id')
det = ((D.l_a < -6) | ((D.l_h < -6) & (D.l_c < -6))).reindex(S.source_id).fillna(False).values.astype(bool)
Q = load(); nu = S.nu_eff_used_in_astrometry.values; g = S.phot_g_mean_mag.values; ruwe = S.ruwe.values; sid = S.source_id.values
eps = S.agis_source_excess_noise.fillna(0).values
red = (nu < 1.40) & ~det & (ruwe < 1.4); sun = (nu >= 1.5) & (nu < 1.65) & ~det & (ruwe < 1.4)
print(f'median eps (mas): red {np.median(eps[red]):.3f}, Sun-like {np.median(eps[sun]):.3f}')
use = np.flatnonzero(red | sun); R = {}
for i in use:
    q = Q[sid[i]]; A = design7(q); C = colour_terms(q); late = q['t'] >= 1.0; n = len(q['t']); rec = {}
    for lab, ee in (('W1', np.sqrt(q['e']**2 + eps[i]**2 / q['n'])), ('W2', np.sqrt(q['e']**2 + eps[i]**2))):
        r0 = lsq(A, q['w'], ee)[1] / ee; c3 = np.sum((lsq(np.c_[A, C], q['w'], ee)[1] / ee)**2); c0 = np.sum(r0**2)
        rec[lab] = (np.sum(r0[late]**2), late.sum(), np.sum(r0[~late]**2), (~late).sum(), c0 / (n - 7), c3 / (n - 10), c0 - c3 > 11.34)
    R[i] = rec
rows = []
for lab in ('W1', 'W2'):
    for name, cm in (('red', red), ('Sun-like', sun)):
        for g0, g1 in ((5, 9), (9, 11), (11, 13), (13, 15), (15, 16), (None, None)):
            m = np.flatnonzero(cm & ((g >= g0) & (g < g1) if g0 is not None else True))
            if len(m) < 30: continue
            a = np.array([R[i][lab] for i in m], dtype=float)
            rows.append(dict(weights=lab, stars=name, G=f'{g0}-{g1}' if g0 is not None else 'all', N=len(m),
                             after_2018_5=round(np.sqrt(a[:, 0].sum() / a[:, 1].sum()), 2), before_2018_5=round(np.sqrt(a[:, 2].sum() / a[:, 3].sum()), 2),
                             median_chi2_dof_none=round(np.median(a[:, 4]), 2), median_chi2_dof_free_colour=round(np.median(a[:, 5]), 2),
                             colour_term_significant_pct=round(100 * a[:, 6].mean())))
T = pd.DataFrame(rows); print(T.to_string(index=False)); T.to_csv(OUT + '/table1b.csv', index=False)

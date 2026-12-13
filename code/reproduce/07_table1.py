"""Table 1: residual scatter / stated error after and before 2018.5, and pooled chi2/dof, before -> after the Table 2
correction, for ALL stars without a detected orbit and with RUWE < 1.4 in each colour and G bin (G = phot_g_mean_mag).
Also prints the star counts quoted in the Table 1 caption."""
import numpy as np, pandas as pd
from common import load, stars, design7, colour_terms, lsq, OUT
from correction import beta_table
S = stars(); D = pd.read_csv(OUT + '/search_primary.csv').set_index('source_id')
det = ((D.l_a < -6) | ((D.l_h < -6) & (D.l_c < -6))).reindex(S.source_id).fillna(False).values.astype(bool)
Q = load(); nu = S.nu_eff_used_in_astrometry.values; g = S.phot_g_mean_mag.values; ruwe = S.ruwe.values; sid = S.source_id.values
rows = []; edges = ((5, 9), (9, 11), (11, 13), (13, 15), (15, 16))
for lab, cm in (('red', nu < 1.40), ('Sun-like', (nu >= 1.5) & (nu < 1.65))):
    ok = cm & ~det & (ruwe < 1.4); shown = 0
    print(f'{lab}: {cm.sum()} stars, {(cm & det).sum()} with a detected orbit, {(cm & ~det & (ruwe >= 1.4)).sum()} more with RUWE >= 1.4, '
          f'{ok.sum()} left; outside G 5-16: {(ok & ((g < 5) | (g >= 16))).sum()}')
    for g0, g1 in edges:
        m = np.flatnonzero(ok & (g >= g0) & (g < g1))
        if len(m) < 30:
            print(f'   row G {g0}-{g1} omitted ({len(m)} stars)'); continue
        shown += len(m); Sm = np.zeros((2, 2)); N = np.zeros(2); X = np.zeros(2); dof = 0
        for i in m:
            q = Q[sid[i]]; A = design7(q); C = colour_terms(q); late = q['t'] >= 1.0
            r0 = lsq(A, q['w'], q['e'])[1] / q['e']; rF = lsq(A, q['w'] - C @ beta_table(nu[i]), q['e'])[1] / q['e']
            Sm[0] += [np.sum(r0[late]**2), np.sum(r0[~late]**2)]; Sm[1] += [np.sum(rF[late]**2), np.sum(rF[~late]**2)]
            N += [late.sum(), (~late).sum()]; X += [np.sum(r0**2), np.sum(rF**2)]; dof += len(r0) - 7
        a = np.sqrt(Sm / N)
        rows.append(dict(stars=lab, G=f'{g0}-{g1}', N=len(m), after_2018_5=f'{a[0,0]:.2f} -> {a[1,0]:.2f}',
                         before_2018_5=f'{a[0,1]:.2f} -> {a[1,1]:.2f}', chi2_dof=f'{X[0]/dof:.2f} -> {X[1]/dof:.2f}'))
    print(f'   stars in shown rows: {shown}')
T = pd.DataFrame(rows); print(T.to_string(index=False)); T.to_csv(OUT + '/table1.csv', index=False)

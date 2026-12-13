"""Section 3.4: held-out test of the correction. The training-half coefficients of Eq. 2 (data/heldout_training_coefficients.csv)
are applied unchanged to the test half (column heldout_test_half of the star table); stars with a detected orbit are excluded.
chi2/dof uses dof n - 7 (no term, fixed formula) and n - 10 (free three-coefficient term).  -> results/heldout_test.csv"""
import os, numpy as np, pandas as pd
from common import load, stars, design7, colour_terms, lsq, OUT, DATA
K = pd.read_csv(os.path.join(DATA, 'heldout_training_coefficients.csv')).iloc[0]
nu0, ck = K.nu0, np.array([K.c1, K.c2, K.c3])
S = stars().set_index('source_id'); D = pd.read_csv(OUT + '/search_primary.csv').set_index('source_id')
det = (D.l_a < -6) | ((D.l_h < -6) & (D.l_c < -6))
Q = load(); rows = []
for sid in S.index[S.heldout_test_half == 1]:
    q = Q[sid]; A = design7(q); C = colour_terms(q); n = len(q['t'])
    c0 = lsq(A, q['w'], q['e'])[2]; cF = lsq(A, q['w'] - C @ (ck * max(nu0 - q['nu_eff'], 0.0)), q['e'])[2]; c3 = lsq(np.c_[A, C], q['w'], q['e'])[2]
    rows.append(dict(source_id=sid, nu_eff=q['nu_eff'], n=n, detected=int(det[sid]), chi2_none=c0, chi2_formula=cF, chi2_free=c3))
T = pd.DataFrame(rows); T.to_csv(OUT + '/heldout_test.csv', index=False)
def report(m, lab):
    d = T[m]; d0, dF, d3 = d.chi2_none / (d.n - 7), d.chi2_formula / (d.n - 7), d.chi2_free / (d.n - 10)
    share = (d.chi2_none - d.chi2_formula) / (d.chi2_none - d.chi2_free)
    b0, bF, b3 = d.chi2_none, d.chi2_formula, d.chi2_free + 3 * np.log(d.n)
    print('%-22s N %5d | median chi2/dof %.3f -> formula %.3f, free %.3f | on medians %.0f %% | star by star %.0f %% | summed %.0f %% | BIC best: none %.0f %%, formula %.0f %%, free %.0f %%' % (
        lab, len(d), d0.median(), dF.median(), d3.median(), 100 * (d0.median() - dF.median()) / (d0.median() - d3.median()), 100 * share.median(),
        100 * (d.chi2_none.sum() - d.chi2_formula.sum()) / (d.chi2_none.sum() - d.chi2_free.sum()),
        100 * np.mean((b0 <= bF) & (b0 <= b3)), 100 * np.mean((bF < b0) & (bF <= b3)), 100 * np.mean((b3 < b0) & (b3 < bF))))
report((T.nu_eff < 1.40) & (T.detected == 0), 'red, no detected orbit')
report((T.nu_eff < 1.22) & (T.detected == 0), 'reddest (nu < 1.22)')
report((T.nu_eff >= 1.50) & (T.nu_eff < 1.65) & (T.detected == 0), 'Sun-like')

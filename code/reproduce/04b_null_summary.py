"""Summary of the null runs (Section 4, Appendix B, Table B1): false signals per search at several thresholds for stars without
a real signal, with the number expected from the F-test probabilities and Poisson 95 % upper limits; the empirical number of
independent periods, N_eff = ln(1 - f) / ln(1 - p); and the null signals that pass all selection rules, split into stars without a
real signal, real-signal stars outside the list of 354 and stars in the list.
Reads results/null_SEED.csv (from 04_null.py) or the shipped results/null_SEED.csv.gz, and results/selected_primary.csv."""
import glob, re, numpy as np, pandas as pd
from scipy.stats import chi2
from common import OUT, in_band
fs = sorted(glob.glob(OUT + '/null_*.csv') + glob.glob(OUT + '/null_*.csv.gz'))
fs = {int(m.group(1)): f for f in fs for m in [re.search(r'null_(\d+)\.csv(\.gz)?$', f)] if m}   # .csv wins over .csv.gz
D = pd.concat([pd.read_csv(f).assign(seed=s) for s, f in sorted(fs.items())]); ns = len(fs)
listed = set(pd.read_csv(OUT + '/selected_primary.csv').source_id)
cl = D[D.real == 0]; rs = D[D.real == 1]
ul = lambda k: chi2.ppf(0.95, 2 * (k + 1)) / 2
print('seeds %d | stars without a real signal %d (%d searches) | real-signal stars %d (%d searches)'
      % (ns, cl.source_id.nunique(), len(cl), rs.source_id.nunique(), len(rs)))
rows = []
for t in (-6, -5, -4, -3, -2):
    k = int((cl.l_h < t).sum()); exp = len(cl) * 10.0**t
    rows.append(dict(threshold_log10_fap=t, clean_false=k, expected=round(exp, 2), ratio=round(k / exp, 2), per_search=round(k / ns, 3),
                     upper95_per_search=round(ul(k) / ns, 3), real_signal_star_false=int((rs.l_h < t).sum()),
                     real_per_search=round((rs.l_h < t).sum() / ns, 2)))
T = pd.DataFrame(rows); print(T.to_string(index=False)); T.to_csv(OUT + '/null_summary.csv', index=False)
for p in (1e-2, 1e-3, 1e-4):
    f = np.mean(cl.l1_h < np.log10(p)); print('empirical N_eff at p = %g: %.0f' % (p, np.log(1 - f) / np.log(1 - p)))
# all selection rules: l_h < -6, l_c < -6, period stable |ln(P_h/P_c)| < 0.05, outside the excluded bands
sel = (D.l_h < -6) & (D.l_c < -6) & (np.abs(np.log(D.P_h / D.P_c)) < 0.05) & ~in_band(D.P_h)
S = D[sel].assign(in_list=lambda d: d.source_id.isin(listed))
S[['seed', 'source_id', 'real', 'in_list', 'P_h', 'l_h', 'P_c', 'l_c']].to_csv(OUT + '/null_full_rules.csv', index=False)
groups = (('stars without a real signal', S.real == 0), ('real-signal stars not in the list of 354', (S.real == 1) & ~S.in_list),
          ('all stars not in the list of 354', ~S.in_list), ('stars in the list of 354', S.in_list))
for lab, m in groups:
    k = int(m.sum()); print('all rules, %-42s %3d signals in %2d stars -> %.2f per search (95 %% upper limit %.2f)'
                           % (lab, k, S[m].source_id.nunique(), k / ns, ul(k) / ns))

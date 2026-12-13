"""Section 4: selection rules, Table 3 and the list of 36 signals not in DR4 tables (needs 01_search.py for all four modes).
Rules: log10 FAP < -6 with colour + scan terms (l_h) and with the colour term alone (l_c), |ln(P_h/P_c)| < 0.05, P_h outside
the four bands. -> results/selected_<mode>.csv, results/signals_36.csv, results/secondary_signals.csv"""
import numpy as np, pandas as pd
from common import OUT, in_band, stars
S = stars().set_index('source_id'); KN = set(S.index[S.in_dr4_nss_or_exoplanet_table == 1])
def select(D):
    a = D.l_h < -6; b = a & ~in_band(D.P_h); c = b & (D.l_c < -6); d = c & (np.abs(np.log(D.P_h / D.P_c)) < 0.05)
    return d, (a.sum(), b.sum(), c.sum(), d.sum())
R = {m: pd.read_csv(OUT + '/search_%s.csv' % m) for m in ('primary', 'orb', 'fixed', 'none')}
sel = {}
for m, D in R.items():
    k, steps = select(D); sel[m] = set(D.source_id[k]); D[k].to_csv(OUT + '/selected_%s.csv' % m, index=False)
    print('%-8s l_h<-6 %d | outside bands %d | + l_c<-6 %d | + stable period %d' % ((m,) + steps))
K354 = sel['primary']; U36 = sorted(K354 - KN)
print('primary: %d signals, %d in DR4 tables, %d not' % (len(K354), len(K354 & KN), len(U36)))
for m in ('orb', 'fixed', 'none'):
    s = sel[m]; print('%-6s %d signals | of the 354: %d | of the 36: %d | further signals not in DR4 tables: %d' % (m, len(s), len(s & K354), len(s & set(U36)), len((s - K354) - KN)))
found = {s: 1 + sum(s in sel[m] for m in ('orb', 'fixed', 'none')) for s in U36}
pd.DataFrame(dict(source_id=U36, found=[found[s] for s in U36])).to_csv(OUT + '/signals_36.csv', index=False)
print('found by 4/3/2/1 versions:', [sum(v == k for v in found.values()) for k in (4, 3, 2, 1)])
sec = sorted(set().union(*[sel[m] - K354 for m in ('orb', 'fixed', 'none')]) - KN)
P = R['primary'].set_index('source_id'); rows = []
for s in sec:
    d = dict(source_id=s, primary_period_d=P.at[s, 'P_h'], primary_log10_fap=P.at[s, 'l_h'])
    for m in ('orb', 'fixed', 'none'):
        X = R[m].set_index('source_id'); d[m + '_period_d'] = X.at[s, 'P_h']; d[m + '_log10_fap'] = X.at[s, 'l_h']; d[m + '_selected'] = int(s in sel[m])
    rows.append(d)
pd.DataFrame(rows).to_csv(OUT + '/secondary_signals.csv', index=False); print('secondary signals:', len(rows))

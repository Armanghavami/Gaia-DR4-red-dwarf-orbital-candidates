"""a50 (photocentre semi-major axis at which half of the injected orbits with P = 30-1,500 d are recovered) with 1,000
bootstrap resamplings of the injected stars (seed 7). Recovered: log10 FAP < -6, outside the bands, period within 10 %."""
import numpy as np, pandas as pd
from common import OUT, in_band
D = pd.read_csv(OUT + '/injections.csv'); m0 = (D.P > 30) & (D.P < 1500)
bs = np.linspace(np.log10(0.03), np.log10(1.5), 13); cen = 0.5 * (bs[1:] + bs[:-1])
def a50(x, y):
    f = np.array([y[(x >= bs[i]) & (x < bs[i + 1])].mean() for i in range(12)]); return 10**np.interp(0.5, f, cen)
B = np.random.default_rng(7); rows = []
for gl, m in (('red', m0 & (D.nu_eff < 1.40)), ('Sun-like', m0 & (D.nu_eff >= 1.45))):
    d = D[m]; x = np.log10(d.a0.values)
    rec = {k: ((d['l_' + k] < -6) & ~in_band(d['P_' + k]) & (np.abs(np.log(d['P_' + k] / d.P)) < 0.1)).values for k in ('none', 'fixed', 'free')}
    base = {k: a50(x, rec[k]) for k in rec}
    boots = {k: [] for k in rec}
    for _ in range(1000):
        j = B.integers(0, len(d), len(d))
        for k in rec: boots[k].append(a50(x[j], rec[k][j]))
    for k in rec:
        lo, hi = np.percentile(boots[k], [2.5, 97.5]); rows.append(dict(sample=gl, version=k, n=len(d), a50_mas=base[k], ci95_lo=lo, ci95_hi=hi))
    g = 1 - np.array(boots['fixed']) / np.array(boots['none'])
    print('%s: gain of the fixed formula %.1f %% (95 %% CI %.1f-%.1f %%)' % (gl, 100 * (1 - base['fixed'] / base['none']), *np.percentile(100 * g, [2.5, 97.5])))
T = pd.DataFrame(rows); print(T.to_string(index=False)); T.to_csv(OUT + '/injection_summary.csv', index=False)

"""Figure 1: (a, b) residual scatter / stated error in quarter-year bins for 301 red dwarfs and 301 matched Sun-like stars
(data/matched_pairs_301.csv), before and after Eq. 2; (c) colour coefficient fitted star by star, median per nu_eff bin
(bootstrap errors, seed 5), with Eq. 2."""
import os, numpy as np, pandas as pd
from figstyle import plt, BLUE, INK, GREY, RED, plab
from common import load, stars, design7, colour_terms, lsq, OUT, DATA
from correction import NU0, C_K
Q = load(); S = stars(); M = pd.read_csv(os.path.join(DATA, 'matched_pairs_301.csv'))
D = pd.read_csv(OUT + '/search_primary.csv').set_index('source_id'); det = ((D.l_a < -6) | ((D.l_h < -6) & (D.l_c < -6)))
edges = np.arange(-2.75, 2.76, 0.25); cent = 0.5 * (edges[1:] + edges[:-1]) + 2017.5; nb = len(edges) - 1
def prof(ids):
    S0 = np.zeros(nb); SF = np.zeros(nb); N = np.zeros(nb)
    for sid in ids:
        q = Q[sid]; A = design7(q); C = colour_terms(q); a = max(NU0 - q['nu_eff'], 0)
        z0 = lsq(A, q['w'], q['e'])[1] / q['e']; zF = lsq(A, q['w'] - a * C @ C_K, q['e'])[1] / q['e']
        k = np.digitize(q['t'], edges) - 1; ok = (k >= 0) & (k < nb)
        S0 += np.bincount(k[ok], z0[ok]**2, minlength=nb); SF += np.bincount(k[ok], zF[ok]**2, minlength=nb); N += np.bincount(k[ok], minlength=nb)
    return np.sqrt(S0 / np.maximum(N, 1)), np.sqrt(SF / np.maximum(N, 1))
r0, rF = prof(M.red_source_id); s0, sF = prof(M.sunlike_source_id)
nu = S.nu_eff_used_in_astrometry.values; keep = ~det.reindex(S.source_id).values; B = []
for sid in S.source_id.values:
    q = Q[sid]; B.append(lsq(np.c_[design7(q), colour_terms(q)], q['w'], q['e'])[0][7:])
B = np.array(B); be = np.arange(1.15, 1.66, 0.025); bc = 0.5 * (be[1:] + be[:-1]); rng = np.random.default_rng(5)
def binmed(y):
    m, e = [], []
    for i in range(len(bc)):
        s = y[(nu >= be[i]) & (nu < be[i + 1]) & keep]
        if len(s) < 20: m.append(np.nan); e.append(np.nan); continue
        m.append(np.median(s)); e.append(np.std([np.median(rng.choice(s, len(s))) for _ in range(200)]))
    return np.array(m), np.array(e)
med = [binmed(B[:, k]) for k in (2, 0, 1)]; med = [med[1], med[2], med[0]]
fig, ax = plt.subplots(1, 3, figsize=(13, 3.8), gridspec_kw=dict(wspace=0.28, width_ratios=[1, 1, 1.05]))
for a, (yR, yS, title) in zip(ax[:2], ((r0, s0, 'Gaia DR4 epoch astrometry as published'), (rF, sF, 'after the correction (Eq. 2)'))):
    a.axvspan(2018.5, 2020.3, color='#f4f4f4', zorder=0)
    a.plot(cent, yR, '-o', color=RED, ms=4, lw=2, label='red dwarfs (301)', zorder=3); a.plot(cent, yS, '-o', color=BLUE, ms=4, lw=2, label='matched Sun-like stars (301)', zorder=3)
    a.axhline(1, color=GREY, lw=.8, ls=(0, (3, 2))); a.set_xlim(2014.7, 2020.3); a.set_ylim(0.6, 2.6); a.set_xlabel('year'); a.set_title(title, fontsize=9.5)
ax[0].set_ylabel('residual scatter / stated error'); ax[0].legend(loc='upper left'); plab(ax[0], 'a'); plab(ax[1], 'b'); plab(ax[2], 'c')
a = ax[2]; vv = np.linspace(1.15, 1.65, 200)
for (m, e), k, col, lab in zip(med, range(3), ('#8a8a8a', '#e07b20', INK), ('before 2016.0', '2016.0 to 2018.5', 'after 2018.5')):
    a.errorbar(bc, m, e, fmt='o', ms=4, color=col, lw=1, capsize=0, label=lab, zorder=3); a.plot(vv, C_K[k] * np.clip(NU0 - vv, 0, None), '-', color=col, lw=1.5, alpha=.8)
a.axhline(0, color=GREY, lw=.8, ls=(0, (3, 2))); a.set_xlabel('effective wavenumber  $\\nu_{\\rm eff}$  (µm$^{-1}$)'); a.set_ylabel('colour coefficient $\\beta$ (µm$^{-1}$)')
a.set_title('coefficient per star (median per bin) and Eq. 2', fontsize=9.5); a.legend(loc='upper right', title='time span', title_fontsize=8)
fig.savefig(OUT + '/figure1.png', bbox_inches='tight'); print('figure1.png')

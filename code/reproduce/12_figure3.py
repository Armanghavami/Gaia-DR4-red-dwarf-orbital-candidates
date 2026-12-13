"""Figure 3: sky orbits of six planet-mass candidates without flag C and of HD 20782 b. Best Keplerian orbit on a grid (period within 5 % of
the posterior median, e <= 0.8), positions after removing the seven astrometric terms (with acceleration) and the colour terms, averaged in 8 phase bins."""
import numpy as np, pandas as pd
from figstyle import plt, BLUE, INK, GREY, ORANGE
from common import load, OUT
from epoch import design7, colour_terms, lsq
from orbit_posterior import ti_design, ti_to_a0, kepler_E
d = pd.read_csv(OUT + '/candidates.csv').set_index('gaia_dr4_source_id'); d['known_planet'] = d.known_planet.fillna('')
new = d[d.known_planet == ''].reset_index(); num = {int(s): i + 1 for i, s in enumerate(new.gaia_dr4_source_id)}
order = [6366064851858896512, 3027746820345132160, 3946438125929224320, 2109204154977821568, 5438597210097344128, 1493134527073265792, 5060104351007433472]   # no candidate that needs free colour terms (flag C)
Q = load(); fig, axs = plt.subplots(2, 4, figsize=(11, 6.2), gridspec_kw=dict(wspace=0.35, hspace=0.55))
for i, (a, sid) in enumerate(zip(axs.flat, order)):
    q = Q[sid]; base = np.c_[design7(q), colour_terms(q)]; n = len(q['t'])
    sc = np.sqrt(max(lsq(base, q['w'], q['e'])[2] / (n - base.shape[1]), 1)); e_ = q['e'] * sc; P0 = d.at[sid, 'period_d'] / 365.25; best = (np.inf,)
    for P in P0 * np.exp(np.linspace(-0.05, 0.05, 11)):
        for ecc in np.arange(0, 0.81, 0.1):
            for tp in np.linspace(0, P, 24, endpoint=False):
                x, r, c = lsq(np.c_[base, ti_design(q, P, ecc, tp)], q['w'], e_)
                if c < best[0]: best = (c, P, ecc, tp, x)
    _, P, ecc, tp, x = best; nb = base.shape[1]; wres = q['w'] - base @ x[:nb]; A, B, F, G = x[nb:]; ph = ((q['t'] - tp) / P) % 1.0; pts = []
    for b in range(8):
        m = (ph >= b / 8) & (ph < (b + 1) / 8)
        if m.sum() < 4: continue
        D = np.c_[q['s'][m], q['c'][m]] / e_[m][:, None]; cov = np.linalg.inv(D.T @ D); v = cov @ D.T @ (wres[m] / e_[m]); pts.append((v[0], v[1], np.sqrt(cov[0, 0]), np.sqrt(cov[1, 1])))
    E = kepler_E(np.linspace(0, 2 * np.pi, 300), ecc); X = np.cos(E) - ecc; Y = np.sqrt(1 - ecc * ecc) * np.sin(E)
    cx, cy = B * X + G * Y, A * X + F * Y; known = d.at[sid, 'known_planet'] != ''; col = GREY if known else BLUE
    a.plot(-cx, cy, color=ORANGE, lw=1.6, zorder=2)
    for pa, pb, ea, eb in pts: a.errorbar(-pa, pb, xerr=ea, yerr=eb, fmt='o', color=col, ms=4, elinewidth=.9, capsize=0, zorder=3)
    R = max(np.abs(np.r_[cx, cy, [p[0] for p in pts], [p[1] for p in pts]]).max() * 1.3, 0.05)
    a.set_xlim(R, -R); a.set_ylim(-R, R); a.set_aspect('equal'); a.axhline(0, color='#eee', lw=.7, zorder=0); a.axvline(0, color='#eee', lw=.7, zorder=0)
    a.tick_params(labelsize=7.5); a.locator_params(nbins=3)
    a.set_title('HD 20782 b (known)' if known else 'No. %d   %.1f M$_J$' % (num[sid], d.at[sid, 'companion_mass_mjup']), fontsize=9.5, color='#555' if known else INK)
    a.text(0.5, -0.3, 'best fit P = %.0f d, e = %.1f; d = %.0f pc' % (P * 365.25, ecc, d.at[sid, 'dist_pc']), transform=a.transAxes, ha='center', fontsize=7.8, color='#444')
    if i % 4 == 0: a.set_ylabel('Δδ (mas)', fontsize=8.5)
    a.set_xlabel('Δα* (mas)', fontsize=8.5, labelpad=1)
ax = axs.flat[7]; ax.axis('off'); ax.text(0, 0.85, 'How to read these panels', fontsize=9, fontweight='bold', transform=ax.transAxes)
ax.text(0, 0.12, 'Blue points: Gaia DR4 positions,\nafter removing parallax, proper\nmotion, acceleration and the colour\nterm, averaged in 8 orbital phase\nbins (±1σ).\n\nOrange line: best Keplerian orbit.\n\nNorth up, east left. Grey: a known\nplanet recovered by the same search.', fontsize=8, color='#333', transform=ax.transAxes, va='bottom')
fig.savefig(OUT + '/figure3.png', bbox_inches='tight'); print('figure3.png')

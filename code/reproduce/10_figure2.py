"""Figure 2: companion mass against period, and host mass against distance (from results/candidates.csv).
Medians above the plot (companion heavier than the host) are drawn at the top edge as upward triangles."""
import numpy as np, pandas as pd
from figstyle import plt, BLUE, INK, GREY, LIGHT, ORANGE
from common import OUT
d = pd.read_csv(OUT + '/candidates.csv'); d['known_planet'] = d.known_planet.fillna(''); d['flags'] = d['flags'].fillna('')
C = {'planet': BLUE, 'planet or brown dwarf': '#7b4fc9', 'unconstrained': '#2f7f6f', 'brown dwarf': ORANGE, 'brown dwarf or star': '#b5651d', 'star': GREY}
TOP = 380.0
L = {'planet': 'planet-mass (84 % below 13 MJ)', 'planet or brown dwarf': 'planet or brown dwarf', 'brown dwarf': 'brown dwarf', 'brown dwarf or star': 'brown dwarf or star', 'star': 'low-mass star', 'unconstrained': 'unconstrained (planet to star)'}
fig, (a, b) = plt.subplots(1, 2, figsize=(10.5, 4.3), gridspec_kw=dict(wspace=0.27, width_ratios=[1.25, 1])); new = d[d.known_planet == '']
for k in C:
    s = new[new.type == k].copy(); s['mass_p84'] = s.mass_p84.clip(upper=1e4); up = s.companion_mass_mjup > TOP; s.loc[up, 'companion_mass_mjup'] = TOP
    lp = s['flags'].str.contains('L') & ~up; weak = s['flags'].str.contains('C')
    a.errorbar(s.period_d, s.companion_mass_mjup, xerr=[s.period_d - s.period_p16, s.period_p84 - s.period_d], yerr=[s.companion_mass_mjup - s.mass_p16, s.mass_p84 - s.companion_mass_mjup], fmt='none', ecolor=C[k], elinewidth=.8, alpha=.45, zorder=2)
    a.scatter(s.period_d[~lp], s.companion_mass_mjup[~lp], s=36, color=C[k], edgecolor='white', lw=.7, label=L[k], zorder=3)
    a.scatter(s.period_d[lp], s.companion_mass_mjup[lp], s=36, facecolor='white', edgecolor=C[k], lw=1.3, zorder=3)
    a.scatter(s.period_d[up], s.companion_mass_mjup[up], s=60, marker='^', facecolor='white', edgecolor=C[k], lw=1.3, zorder=3)
    a.scatter(s.period_d[weak], s.companion_mass_mjup[weak], s=120, facecolor='none', edgecolor=INK, lw=.7, ls=(0, (2, 1.5)), zorder=4)
    b.scatter(s.dist_pc, s.star_mass_msun, s=36, color=C[k], edgecolor='white', lw=.7, zorder=3)
k = d[d.known_planet != ''].copy()
a.errorbar(k.period_d, k.companion_mass_mjup, yerr=[k.companion_mass_mjup - k.mass_p16, k.mass_p84 - k.companion_mass_mjup], fmt='none', ecolor=INK, elinewidth=.8, alpha=.5, zorder=2)
a.scatter(k.period_d, k.companion_mass_mjup, marker='*', s=160, color=INK, edgecolor='white', lw=.6, label='recovered known planet', zorder=5)
b.scatter(k.dist_pc, k.star_mass_msun, marker='*', s=160, color=INK, edgecolor='white', lw=.6, zorder=5)
for _, r in k.iterrows():
    a.annotate(r.known_planet, (r.period_d, r.companion_mass_mjup), xytext=(40, 0.55) if r.known_planet.startswith('GJ') else (900, 0.8), fontsize=8, color=INK, arrowprops=dict(arrowstyle='-', color='#999', lw=.7))
a.axhline(13, color=LIGHT, lw=.9, zorder=0); a.axhline(80, color=LIGHT, lw=.9, zorder=0)
a.scatter([], [], s=36, facecolor='white', edgecolor=GREY, lw=1.3, label='period may exceed data span')
a.scatter([], [], s=60, marker='^', facecolor='white', edgecolor=GREY, lw=1.3, label='median heavier than the host')
a.scatter([], [], s=120, facecolor='none', edgecolor=INK, lw=.7, ls=(0, (2, 1.5)), label='needs free colour terms (least secure)')
a.set_xscale('log'); a.set_yscale('log'); a.set_xlim(8, 12000); a.set_ylim(0.3, 400)
a.set_xticks([10, 30, 100, 300, 1000, 3000, 10000]); a.set_xticklabels(['10', '30', '100', '300', '1000', '3000', '10000'])
a.set_yticks([1, 3, 10, 30, 100, 300]); a.set_yticklabels(['1', '3', '10', '30', '100', '300'])
a.set_xlabel('orbital period (days)'); a.set_ylabel('companion mass (Jupiter masses)'); a.set_title('a  Companion mass and period')
a.legend(loc='upper center', bbox_to_anchor=(0.62, -0.15), ncol=2, fontsize=8)
b.set_xlabel('distance (pc)'); b.set_ylabel('host star mass (M$_\\odot$)'); b.set_xlim(0, 52); b.set_ylim(0, 1.2)
b.axhspan(0, 0.6, color='#f6f6f6', zorder=0); b.text(1.5, 0.03, 'red dwarfs', fontsize=8, color='#777'); b.set_title('b  Host stars')
fig.savefig(OUT + '/figure2.png', bbox_inches='tight'); print('figure2.png')

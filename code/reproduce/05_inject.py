"""Section 3.5: injection-recovery. Keplerian orbits (P 10-3,000 d log-uniform, e 0-0.5, a0 0.03-1.5 mas log-uniform, random
orientation) injected into 3,000 red dwarfs (nu_eff < 1.40) and 1,500 Sun-like stars (1.45-1.70) without a detected signal,
searched with scan terms (a) without colour term, (b) with Eq. 2 corrected positions, (c) with three free colour terms.
The 4,500 stars and the seed of each injection are listed in data/injection_stars.csv (drawn in the paper with
numpy default_rng(11) from the stars without a detected orbit, in the order of the original archive download; seed
1000 + k for injection k). Set REDRAW=1 to draw a new set the same way from the order of the data file.
-> results/injections.csv"""
import os, numpy as np, pandas as pd
from concurrent.futures import ProcessPoolExecutor
from common import DATA, load, design7, colour_terms, scan_terms, lsq, fixed_correction, OUT, NPROC
from search import search
from orbit_posterior import ti_design, thiele_innes
def one(item):
    sid, q, seed = item; rng = np.random.default_rng(seed)
    P = 10**rng.uniform(1, np.log10(3000)); ecc = rng.uniform(0, 0.5); a0 = 10**rng.uniform(np.log10(0.03), np.log10(1.5))
    om, Om = rng.uniform(0, 2 * np.pi, 2); inc = np.arccos(rng.uniform(-1, 1)); tp = rng.uniform(0, P / 365.25)
    sig = ti_design(q, P / 365.25, ecc, tp) @ thiele_innes(a0, np.cos(inc), Om, om)
    A7 = design7(q); C = colour_terms(q); H = scan_terms(q); out = dict(source_id=sid, nu_eff=q['nu_eff'], G=q['g'], n=len(q['t']), P=P, ecc=ecc, a0=a0)
    for lab, w, B in (('none', q['w'], np.c_[A7, H]), ('fixed', fixed_correction(q), np.c_[A7, H]), ('free', q['w'], np.c_[A7, C, H])):
        q2 = dict(q); q2['w'] = w + sig; Pf, l = search(q2, B); out['P_' + lab] = Pf; out['l_' + lab] = l
    return out
if __name__ == '__main__':
    Q = load(); D = pd.read_csv(OUT + '/search_primary.csv').set_index('source_id')
    det = set(D.index[(D.l_a < -6) | ((D.l_h < -6) & (D.l_c < -6))])
    if os.environ.get('REDRAW'):
        rng = np.random.default_rng(11)
        red = [s for s, q in Q.items() if q['nu_eff'] < 1.40 and s not in det]; sun = [s for s, q in Q.items() if 1.45 <= q['nu_eff'] < 1.70 and s not in det]
        pick = list(rng.choice(red, 3000, replace=False)) + list(rng.choice(sun, 1500, replace=False))
        items = [(int(s), Q[int(s)], 1000 + k) for k, s in enumerate(pick)]
    else:
        L = pd.read_csv(os.path.join(DATA, 'injection_stars.csv'))
        items = [(int(s), Q[int(s)], int(k)) for s, k in zip(L.source_id, L.seed)]
    with ProcessPoolExecutor(NPROC) as ex:
        R = list(ex.map(one, items, chunksize=20))
    pd.DataFrame(R).to_csv(OUT + '/injections.csv', index=False); print('done', len(R))

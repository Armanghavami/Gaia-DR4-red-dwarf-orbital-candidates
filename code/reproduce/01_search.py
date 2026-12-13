"""Section 4 and Table 3: the period search in four versions.
  python3 01_search.py primary   # bases A7, A7+colour, A7+colour+scan (centroid errors)      -> results/search_primary.csv
  python3 01_search.py orb       # A7+colour, A7+colour+scan with excess noise re-evaluated under the orbit (needs 02 first)
  python3 01_search.py fixed     # positions corrected by Eq. 2; bases A7, A7+scan
  python3 01_search.py none      # no colour term; bases A7, A7+scan
Each base gives (best period P in days, trial-corrected log10 FAP)."""
import sys, numpy as np, pandas as pd
from concurrent.futures import ProcessPoolExecutor
from common import load, design7, colour_terms, scan_terms, lsq, fixed_correction, OUT, NPROC
from search import search
MODE = sys.argv[1]
EPSO = pd.read_csv(OUT + '/excess_noise_orbit.csv').set_index('source_id')['eps_orbit_mas'].to_dict() if MODE == 'orb' else {}
def one(item):
    sid, q = item; e = q['e']; A7 = design7(q); C = colour_terms(q); H = scan_terms(q); q2 = dict(q)
    if MODE == 'primary':
        bases = (('a', A7), ('c', np.c_[A7, C]), ('h', np.c_[A7, C, H]))
    elif MODE == 'orb':
        e = np.sqrt(e**2 + EPSO.get(sid, 0.0)**2 / q['n']); bases = (('c', np.c_[A7, C]), ('h', np.c_[A7, C, H]))
    elif MODE == 'fixed':
        q2['w'] = fixed_correction(q); bases = (('c', A7), ('h', np.c_[A7, H]))
    else:
        bases = (('c', A7), ('h', np.c_[A7, H]))
    out = dict(source_id=sid, n=len(q['t']))
    for lab, B in bases:
        P, l = search(q2, B, e); out['P_' + lab] = P; out['l_' + lab] = l
    return out
if __name__ == '__main__':
    Q = load()
    with ProcessPoolExecutor(NPROC) as ex:
        R = list(ex.map(one, list(Q.items()), chunksize=100))
    pd.DataFrame(R).to_csv(OUT + '/search_%s.csv' % MODE, index=False); print('done', MODE, len(R))

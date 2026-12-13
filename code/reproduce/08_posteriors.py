"""Section 5: orbit posteriors of the 36 signals (needs results/signals_36.csv and search_primary.csv).
  python3 08_posteriors.py base [n_steps]       # paper: 24,000 steps
  python3 08_posteriors.py base 96000 ids       # paper: 96,000 steps for the seven stars with tau > 900 (they replace the
                                                # 24,000-step chains in results/posterior_base.pkl; see run_all.sh)
  python3 08_posteriors.py pmax10k 16000 ids    # prior variants on a comma-separated list of source ids
  python3 08_posteriors.py ekipping 16000 ids
The sampler starts from the best Keplerian on a grid within +-15 % of a start period. The paper used the periods in
data/posterior_start_periods.csv (best period of an earlier eccentric grid fit); without that file the period of the
primary search is used. Seeds: source_id mod 2^32 for the start, the moves and the mass draws; the paper's chains were run
with this script.  -> results/posterior_<prior>.pkl"""
import os, sys, pickle, numpy as np, pandas as pd
from concurrent.futures import ProcessPoolExecutor
from common import DATA, load, stars, OUT, NPROC
from orbit_posterior import sample_full
PRIOR = sys.argv[1] if len(sys.argv) > 1 else 'base'; NSTEP = int(sys.argv[2]) if len(sys.argv) > 2 else 24000
ids = [int(x) for x in sys.argv[3].split(',')] if len(sys.argv) > 3 else pd.read_csv(OUT + '/signals_36.csv').source_id.tolist()
S = stars().set_index('source_id'); P0 = pd.read_csv(OUT + '/search_primary.csv').set_index('source_id').P_h
_sp = os.path.join(DATA, 'posterior_start_periods.csv')
if os.path.exists(_sp):
    P0 = pd.read_csv(_sp).set_index('source_id').start_period_d.combine_first(P0)
def one(item):
    sid, q = item; s = S.loc[sid]
    r = sample_full(q, float(P0[sid]), float(s.parallax), float(s.parallax_error), float(s.phot_g_mean_mag), n_steps=NSTEP, seed=sid % 2**32, prior=PRIOR)
    r['sid'] = sid; return r
if __name__ == '__main__':
    Q = load(); items = [(s, Q[s]) for s in ids]
    with ProcessPoolExecutor(NPROC) as ex:
        R = list(ex.map(one, items))
    for r in R: r['n_steps'] = NSTEP
    tag = PRIOR + ('' if len(sys.argv) <= 3 else ('_long' if PRIOR == 'base' else '_sub'))
    pickle.dump(R, open(OUT + '/posterior_%s.pkl' % tag, 'wb')); print('done', tag, len(R))

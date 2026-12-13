"""Section 4: visit-block permutation null. Each star keeps its fitted non-orbital structure (A7 + colour + scan terms); its
normalised residuals are permuted in whole visits (transits < 1.5 d apart) among visits with the same number of transits, and
the search is rerun. Stars with a real signal (log10 FAP < -3 in any real-data search) have their best circular orbit removed
first. Seeds 1-20 in the paper.  python3 04_null.py SEED  -> results/null_SEED.csv
(The paper's own runs are shipped as results/null_SEED.csv.gz, with the colour-only columns kept only where l_h < -6.)
Columns: P/l for bases A7+colour (c), A7+colour+scan (h) [and A7 (a) with argument 'all'], single-period log10 p (l1_*), real (1 = real-signal star)."""
import sys, numpy as np, pandas as pd
from concurrent.futures import ProcessPoolExecutor
from common import load, design7, colour_terms, scan_terms, lsq, OUT, NPROC
from search import periodogram, PERIODS_D, log10_fap
from orbit_posterior import ti_design
SEED = int(sys.argv[1]); ALL = len(sys.argv) > 2 and sys.argv[2] == 'all'     # 'all' also runs the A7-only base
REAL = pd.read_csv(OUT + '/search_primary.csv').set_index('source_id')
def one(item):
    sid, q = item; rng = np.random.default_rng((int(sid) * 1000003 + SEED * 7919) % (2**32))
    e = q['e']; n = len(q['t']); A7 = design7(q); C = colour_terms(q); H = scan_terms(q); Bh = np.c_[A7, C, H]
    r = REAL.loc[sid]; Porb = r.P_h if r.l_h < -3 else (r.P_c if r.l_c < -3 else (r.P_a if r.l_a < -3 else None))
    if Porb is None:
        x, res, _ = lsq(Bh, q['w'], e)
    else:
        x, res, _ = lsq(np.c_[Bh, ti_design(q, Porb / 365.25, 0.0, 0.0)], q['w'], e); x = x[:Bh.shape[1]]
    z = res / e; o = np.argsort(q['t']); g = np.r_[0, np.cumsum(np.diff(q['t'][o]) > 1.5 / 365.25)]
    blocks = [o[g == k] for k in range(g.max() + 1)]; sizes = np.array([len(b) for b in blocks]); newz = np.empty(n)
    for s_ in np.unique(sizes):
        idx = np.flatnonzero(sizes == s_); perm = rng.permutation(idx)
        for a, b in zip(idx, perm):
            newz[blocks[a]] = z[blocks[b]]
    q2 = dict(q); q2['w'] = Bh @ x + newz * e; out = dict(source_id=sid, n=n, real=int(Porb is not None))
    for lab, B in ((('a', A7),) if ALL else ()) + (('c', np.c_[A7, C]), ('h', Bh)):
        c0 = lsq(B, q2['w'], e)[2]; p = periodogram(q2, B, e); i = int(np.argmin(p))
        out['P_' + lab] = PERIODS_D[i]; out['l_' + lab] = log10_fap(c0, p[i], n, B.shape[1]); out['l1_' + lab] = log10_fap(c0, p[i], n, B.shape[1], n_eff=1)
    return out
if __name__ == '__main__':
    Q = load()
    with ProcessPoolExecutor(NPROC) as ex:
        R = list(ex.map(one, list(Q.items()), chunksize=100))
    pd.DataFrame(R).to_csv(OUT + '/null_%d.csv' % SEED, index=False); print('done', SEED)

"""Section 4: per-CCD excess noise re-evaluated under the orbit model (needs results/search_primary.csv).
For each star: non-orbital terms (A7 + colour + scan) plus a circular orbit at the primary period; eps >= 0 such that
chi2/dof = 1 with transit variance e^2 + eps^2/n_CCD.  -> results/excess_noise_orbit.csv"""
import numpy as np, pandas as pd
from concurrent.futures import ProcessPoolExecutor
from common import load, design7, colour_terms, scan_terms, OUT, NPROC
from orbit_posterior import excess_noise, ti_design
PH = pd.read_csv(OUT + '/search_primary.csv').set_index('source_id')['P_h'].to_dict()
def one(item):
    sid, q = item
    A = np.c_[design7(q), colour_terms(q), scan_terms(q), ti_design(q, PH[sid] / 365.25, 0.0, 0.0)]
    return dict(source_id=sid, eps_orbit_mas=excess_noise(A, q['w'], q['e'], q['n']))
if __name__ == '__main__':
    Q = load()
    with ProcessPoolExecutor(NPROC) as ex:
        R = list(ex.map(one, list(Q.items()), chunksize=200))
    D = pd.DataFrame(R); D.to_csv(OUT + '/excess_noise_orbit.csv', index=False)
    print('median %.3f mas, zero for %.0f %%' % (D.eps_orbit_mas.median(), 100 * (D.eps_orbit_mas == 0).mean()))

"""Shared helpers for the reproduction scripts. Data files (from the data archive of the Zenodo record) are expected in
../data/ : gaia_dr4_transit_means_50pc.npz and gaia_dr4_stars_50pc.csv. Results are written to ../results/."""
import os, sys, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)
from epoch import design7, colour_terms, scan_terms, lsq          # noqa: E402
from correction import NU0, C_K                                     # noqa: E402
DATA = os.environ.get('GAIA_DR4_DATA', os.path.join(ROOT, 'data')); OUT = os.environ.get('GAIA_OUT', os.path.join(ROOT, 'results'))
os.makedirs(OUT, exist_ok=True)
NPROC = int(os.environ.get('NPROC', '4'))
BANDS = ((30, 33.5), (60, 66.5), (175, 192), (345, 390))      # excluded period bands (days)

def in_band(P):
    P = np.asarray(P); return np.any([(P > a) & (P < b) for a, b in BANDS], axis=0)

def stars():
    return pd.read_csv(os.path.join(DATA, 'gaia_dr4_stars_50pc.csv'))

def load():
    """dict source_id -> transit-mean arrays t (years from J2017.5), w (mas), e (mas), s, c (sin, cos of scan angle),
    pf (parallax factor), cf (transit-mean colour factor, mas um), n (CCDs), plus nu_eff and G"""
    Z = np.load(os.path.join(DATA, 'gaia_dr4_transit_means_50pc.npz')); S = stars().set_index('source_id')
    off = Z['offset']; A = {k: Z[k] for k in ('t', 'w', 'e', 's', 'c', 'pf', 'cf', 'n')}; Q = {}
    only = set(int(x) for x in os.environ['ONLY'].split(',')) if os.environ.get('ONLY') else None   # optional subset for tests
    for i, sid in enumerate(Z['source_id'].tolist()):
        if only is not None and sid not in only:
            continue
        a, b = off[i], off[i + 1]; q = {k: v[a:b] for k, v in A.items()}
        q['nu_eff'] = float(S.at[sid, 'nu_eff_used_in_astrometry']); q['g'] = float(S.at[sid, 'phot_g_mean_mag']); Q[sid] = q
    return Q

def fixed_correction(q):
    """Eq. 2 applied to the transit means (positions corrected with the population formula)"""
    return q['w'] - colour_terms(q) @ (C_K * max(NU0 - q['nu_eff'], 0.0))

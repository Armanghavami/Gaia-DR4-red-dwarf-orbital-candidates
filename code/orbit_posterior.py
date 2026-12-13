"""Keplerian orbit posterior and companion mass (Section 6).

The orbit is sampled (emcee) in Campbell elements with proper priors: log P uniform on 10-30,000 d, e uniform on 0-0.95,
periastron phase uniform, log a0 uniform on 0.001-1000 mas, cos i uniform on -1..1, Omega and omega uniform.
The linear part (the same 14 terms as the search: seven astrometric parameters, i.e. position, parallax, proper motion and a
constant acceleration; three colour coefficients; four scan-angle terms) has flat priors and is marginalised analytically;
its design does not depend on the orbit, so this is a projection. Errors: the per-CCD excess
noise eps is re-evaluated under the best grid Keplerian orbit (transit variance e^2 + eps^2/n_CCD, chi2/dof = 1; eps = 0 when
the centroid errors already give chi2/dof <= 1), as the DR4 documentation prescribes for alternative source models.
Prior variants used in the paper: prior='base' (as above), 'pmax10k' (period below 10,000 d), 'ekipping' (Beta(0.867, 3.03)
on e, Kipping 2013).
Companion mass: photocentre orbit a0 = parallax * a_rel * (M2/(M1+M2) - F2/(F1+F2)), G-band fluxes and host mass from the
Pecaut & Mamajek (2013) dwarf table (file mamajek_MG_mass.txt; companions below 0.075 Msun are taken as dark in G). The
parallax of each sample is drawn from its conditional posterior given that sample's orbit (joint fit of orbit and
astrometry), so the mass uses the parallax of the same model, not the single-star catalogue value."""
import numpy as np, emcee
from epoch import design7, colour_terms, scan_terms
IPLX = 2      # column of the parallax in design7
MJ = 1 / 1047.57
_T = np.loadtxt(__file__.rsplit('/', 1)[0] + '/mamajek_MG_mass.txt' if '/' in __file__ else 'mamajek_MG_mass.txt')
_MS, _MG = _T[:, 0], _T[:, 1]

def mass_from_MG(MG):
    o = np.argsort(_MG); return np.interp(MG, _MG[o], _MS[o])

def MG_from_mass(m):
    return np.where(m < 0.075, 99.0, np.interp(m, _MS, _MG))

def kepler_E(M, e):
    E = M + e * np.sin(M)
    for _ in range(30):
        E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    return E

def ti_design(q, P_yr, e, tp_yr):
    E = kepler_E(2 * np.pi * (q['t'] - tp_yr) / P_yr, e); X = np.cos(E) - e; Y = np.sqrt(1 - e * e) * np.sin(E)
    return np.c_[q['c'] * X, q['s'] * X, q['c'] * Y, q['s'] * Y]      # A, B, F, G

def ti_to_a0(A, B, F, G):
    u = (A * A + B * B + F * F + G * G) / 2; v = A * G - B * F
    return np.sqrt(u + np.sqrt(max(u * u - v * v, 0)))

def base_design(q):
    return np.c_[design7(q), colour_terms(q), scan_terms(q)]

def thiele_innes(a0, cos_i, Omega, omega):
    co, so, cO, sO = np.cos(omega), np.sin(omega), np.cos(Omega), np.sin(Omega)
    return a0 * np.array([co * cO - so * sO * cos_i, co * sO + so * cO * cos_i,
                          -so * cO - co * sO * cos_i, -so * sO + co * cO * cos_i])     # A, B, F, G

def campbell(A, B, F, G):
    a0 = ti_to_a0(A, B, F, G); ci = np.clip((A * G - B * F) / a0**2, -0.999, 0.999)
    s = np.arctan2(B - F, A + G); d = np.arctan2(-(B + F), A - G)
    return a0, ci, (s - d) / 2, (s + d) / 2                                          # a0, cos i, Omega, omega

class _Like:
    def __init__(self, q, base, e):
        self.q, self.e = q, e; self.Qb, self.Rb = np.linalg.qr(base / e[:, None]); self.yw = q['w'] / e
        Ri = np.linalg.inv(self.Rb); self.plx_sd = float(np.sqrt(np.sum(Ri[IPLX]**2)))   # conditional sd of the parallax
    def resid(self, P_d, ecc, phase, a0, ci, Om, om):
        D = ti_design(self.q, P_d / 365.25, ecc, (phase % 1.0) * P_d / 365.25)
        return self.yw - (D @ thiele_innes(a0, ci, Om, om)) / self.e
    def chi2(self, *orbit):
        r = self.resid(*orbit)
        return float(r @ r - np.sum((self.Qb.T @ r)**2))
    def parallax(self, *orbit):
        """conditional posterior mean of the parallax (mas) given the orbit"""
        return float(np.linalg.solve(self.Rb, self.Qb.T @ self.resid(*orbit))[IPLX])

LIM = dict(P=(np.log(10), np.log(30000)), a0=(np.log(1e-3), np.log(1e3)))
PRIOR = {'name': 'base'}

def _log_beta(x, a, b):
    from math import lgamma
    return (a - 1) * np.log(x) + (b - 1) * np.log1p(-x) - (lgamma(a) + lgamma(b) - lgamma(a + b))

def log_post(th, like):
    lP, ecc, ph, la, ci, Om, om = th
    Pmax = np.log(10000.0) if PRIOR['name'] == 'pmax10k' else LIM['P'][1]
    if not (LIM['P'][0] < lP < Pmax and 0 <= ecc < 0.95 and LIM['a0'][0] < la < LIM['a0'][1] and -1 < ci < 1
            and -2 < ph < 3 and -4 * np.pi < Om < 6 * np.pi and -4 * np.pi < om < 6 * np.pi):
        return -np.inf      # periodic angles: uniform over several full periods (keeps walkers finite)
    c = like.chi2(np.exp(lP), ecc, ph, np.exp(la), ci, Om, om)
    lpe = _log_beta(max(ecc, 1e-6), 0.867, 3.03) if PRIOR['name'] == 'ekipping' else 0.0
    return -0.5 * c + lpe if np.isfinite(c) else -np.inf

def excess_noise(A, w, e, n_ccd):
    """per-CCD excess noise eps >= 0 that gives chi2/dof = 1 for design A (transit variance e^2 + eps^2/n_ccd), iterated"""
    eps = 0.0
    for _ in range(4):
        es = np.sqrt(e**2 + eps**2 / n_ccd); Aw = A / es[:, None]; x = np.linalg.lstsq(Aw, w / es, rcond=None)[0]
        r = w - A @ x; dof = len(w) - A.shape[1]
        f = lambda E: np.sum(r**2 / (e**2 + E**2 / n_ccd)) - dof
        if f(0.0) <= 0:
            return 0.0
        lo, hi = 0.0, 1.0
        while f(hi) > 0:
            hi *= 2
        for _ in range(50):
            m = 0.5 * (lo + hi); lo, hi = (m, hi) if f(m) > 0 else (lo, m)
        eps = 0.5 * (lo + hi)
    return eps

def _lsq(A, y, e):
    Aw = A / e[:, None]; x = np.linalg.lstsq(Aw, y / e, rcond=None)[0]; r = (y - A @ x) / e
    return x, float(r @ r)

def sample_full(q, P0_d, plx, plx_err, G, n_steps=24000, burn=None, walkers=48, seed=1, prior='base'):
    """posterior for one star; returns dict with 'samples' (P_d, e, a0_mas, M1_msun, M2_mjup luminous, M2_mjup dark, cos_i),
    plus the parallax of the joint fit (mas); 'eps' (excess noise under the orbit, mas), 'tau' (autocorrelation times), 'acc',
    'chi2_min', 'n', 'nlin'. plx and plx_err (catalogue values) are kept only for reference ('plx_cat')."""
    PRIOR['name'] = prior
    rng = np.random.default_rng(seed); base = base_design(q); n = len(q['t']); e = q['e']
    burn = n_steps // 3 if burn is None else burn
    best = (np.inf,)
    for P in P0_d * np.exp(np.linspace(-0.15, 0.15, 41)):
        for ecc in (0, 0.2, 0.4, 0.6, 0.8):
            for ph in (np.linspace(0, 1, 12, endpoint=False) if ecc > 0 else (0.0,)):
                x, c = _lsq(np.c_[base, ti_design(q, P / 365.25, ecc, ph * P / 365.25)], q['w'], e)
                if c < best[0]:
                    best = (c, P, ecc, ph, x[-4:])
    Ab = np.c_[base, ti_design(q, best[1] / 365.25, best[2], best[3] * best[1] / 365.25)]
    eps = excess_noise(Ab, q['w'], e, q['n']); es = np.sqrt(e**2 + eps**2 / q['n']); like = _Like(q, base, es)
    a0, ci, Om, om = campbell(*best[4]); Om, om = Om % (2 * np.pi), om % (2 * np.pi)
    x0 = np.array([np.log(best[1]), max(best[2], 0.01), best[3], np.log(a0), ci, Om, om])
    p0 = x0 + np.array([1e-3, 0.01, 0.005, 0.01, 0.01, 0.01, 0.01]) * rng.normal(size=(walkers, 7))
    p0[:, 1] = np.clip(p0[:, 1], 0.001, 0.9); p0[:, 4] = np.clip(p0[:, 4], -0.99, 0.99)
    S = emcee.EnsembleSampler(walkers, 7, log_post, args=(like,),
                              moves=[(emcee.moves.DEMove(), 0.6), (emcee.moves.DESnookerMove(), 0.1), (emcee.moves.StretchMove(), 0.3)])
    S._random = np.random.RandomState(seed % 2**32)          # fixed seed for the moves (reproducible runs)
    S.run_mcmc(p0, n_steps, progress=False)
    ch = S.get_chain(discard=burn, thin=10, flat=True); lpc = S.get_log_prob(discard=burn, thin=10, flat=True)
    try:
        tau = S.get_autocorr_time(discard=burn, quiet=True)
    except Exception:
        tau = np.full(7, np.nan)
    out = []
    for k in rng.choice(len(ch), min(3000, len(ch)), replace=False):
        lP, ecc, ph, la, ci, Om, om = ch[k]; P = np.exp(lP); a0 = np.exp(la)
        p = like.parallax(P, ecc, ph, a0, ci, Om, om) + rng.normal() * like.plx_sd     # joint parallax, not the catalogue value
        m1 = mass_from_MG(G + 5 * np.log10(p / 100)) * np.exp(rng.normal(0, 0.10))
        out.append((P, ecc, a0, m1, companion_mass(a0, p, P, m1, True) / MJ, companion_mass(a0, p, P, m1, False) / MJ, ci, p))
    return dict(samples=np.array(out), eps=eps, tau=tau, acc=float(np.mean(S.acceptance_fraction)),
                chi2_min=float(-2 * np.max(lpc)), n=n, nlin=base.shape[1], best_P=best[1], plx_cat=(plx, plx_err))

def sample(q, P0_d, plx, plx_err, G, n_steps=24000, burn=None, walkers=48, seed=1, prior='base'):
    """array of (P_d, e, a0_mas, M1_msun, M2_mjup luminous, M2_mjup dark, cos_i, parallax_mas)"""
    return sample_full(q, P0_d, plx, plx_err, G, n_steps, burn, walkers, seed, prior)['samples']

def companion_mass(a0, plx, P_d, m1, luminous=True):
    """lowest companion mass (Msun) giving photocentre semi-major axis a0 (mas); nan if none"""
    grid = np.exp(np.linspace(np.log(1e-5), np.log(m1), 600))
    arel = (P_d / 365.25)**(2 / 3) * (m1 + grid)**(1 / 3)
    beta = 1 / (1 + 10**(0.4 * (MG_from_mass(grid) - MG_from_mass(np.array(m1))))) if luminous else 0.0
    f = plx * arel * (grid / (m1 + grid) - beta) - a0
    k = np.flatnonzero((f[:-1] < 0) & (f[1:] >= 0))
    if len(k) == 0:
        return np.nan
    i = k[0]; return grid[i] + (grid[i + 1] - grid[i]) * (-f[i]) / (f[i + 1] - f[i])

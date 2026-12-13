"""Self-contained demonstration on a simulated red dwarf (no Gaia data needed): a 3 Jupiter-mass companion in a 600-day
orbit around a 0.3 Msun star at 30 pc, plus a colour-dependent shift after 2018.5. Shows the correction, the search and the
orbit posterior. Runtime about a minute."""
import numpy as np
from epoch import design7, colour_terms, scan_terms, lsq
from correction import correct, beta_formula
from search import search
from orbit_posterior import sample, ti_design, mass_from_MG
rng = np.random.default_rng(3)
n = 110; t = np.sort(rng.uniform(-2.7, 2.4, n)); psi = rng.uniform(0, 2 * np.pi, n)
q = dict(t=t, s=np.sin(psi), c=np.cos(psi), pf=rng.uniform(-1, 1, n), cf=rng.normal(0.4, 0.15, n), e=np.full(n, 0.08), n=np.full(n, 9))
plx = 1000 / 30; nu = 1.28; m1 = 0.3; m2 = 3 / 1047.57; P = 600.0
a0 = plx * (P / 365.25)**(2 / 3) * (m1 + m2)**(1 / 3) * m2 / (m1 + m2)
om, Om, inc = np.radians([40.0, 110.0, 60.0])                       # orientation of the orbit
TI = np.array([np.cos(om) * np.cos(Om) - np.sin(om) * np.sin(Om) * np.cos(inc),     # A
               np.cos(om) * np.sin(Om) + np.sin(om) * np.cos(Om) * np.cos(inc),     # B
               -np.sin(om) * np.cos(Om) - np.cos(om) * np.sin(Om) * np.cos(inc),    # F
               -np.sin(om) * np.sin(Om) + np.cos(om) * np.cos(Om) * np.cos(inc)])   # G
th = ti_design(q, P / 365.25, 0.2, 0.3) @ TI * a0
w = q['s'] * 1.0 + q['c'] * 2.0 + q['pf'] * plx + th + rng.normal(0, 0.08, n)
w = w + (beta_formula(nu)[np.where(t + 2017.5 < 2016, 0, np.where(t + 2017.5 < 2018.5, 1, 2))]) * q['cf']   # simulated colour shift
q['w'] = correct(w, q['cf'], t + 2017.5, nu, form='formula')
P_best, lfap = search(q, np.c_[design7(q), colour_terms(q), scan_terms(q)])
print('best period %.0f d, log10 FAP %.1f' % (P_best, lfap))
G = 5 * np.log10(30 / 10) + 10.6          # absolute G of a 0.3 Msun dwarf is about 10.6
o = sample(q, P_best, plx, 0.03, G, n_steps=6000)
pc = lambda x: np.nanpercentile(x, [16, 50, 84])
print('true: host 0.30 Msun, period 600 d, companion 3.0 MJ')
print('host mass', np.round(pc(o[:, 3]), 3), 'period', np.round(pc(o[:, 0]), 1), 'companion mass (MJ)', np.round(pc(o[:, 4]), 2))

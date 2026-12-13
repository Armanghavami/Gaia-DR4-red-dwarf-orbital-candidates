"""Tables 4 and 5 and the machine-readable candidate table (needs 03, 08 and data/dr4_crossmatch_36.csv).
Mass: luminous-companion solution, or the dark one when no luminous companion reproduces a0. Classes: planet M84 < 13;
unconstrained M16 < 13 and M84 > 80; planet or brown dwarf M16 < 13 < M84 <= 80; brown dwarf M16 >= 13 and M84 <= 80; brown dwarf or star M84 > 80 >= M50; star M50 > 80.
Flags: E P(e > 0.8) > 16 %; L P84 > data span; Y 300 < P50 < 430 d; W log10 FAP > -7; C no signal (log10 FAP > -6) with the
fixed formula or without colour term; N neighbour within 10"; V RVS variable; G Gaia's own periodogram does not support the period."""
import os, pickle, numpy as np, pandas as pd
from common import load, stars, OUT, DATA
S = stars().set_index('source_id'); Q = load(); X = pd.read_csv(os.path.join(DATA, 'dr4_crossmatch_36.csv')).set_index('source_id')
F = pd.read_csv(OUT + '/signals_36.csv').set_index('source_id'); P = pd.read_csv(OUT + '/search_primary.csv').set_index('source_id')
RS = {m: pd.read_csv(OUT + '/search_%s.csv' % m).set_index('source_id') for m in ('fixed', 'none')}
R = pickle.load(open(OUT + '/posterior_base.pkl', 'rb')); NSTEP = int(os.environ.get('NSTEP', '24000')); rows = []
for r in R:
    sid = r['sid']; o = r['samples']; Pd, e, a0, m1, ml, md = o[:, 0], o[:, 1], o[:, 2], o[:, 3], o[:, 4], o[:, 5]
    m = np.where(np.isfinite(ml), ml, md); m = np.where(np.isfinite(m), m, 1e9)   # no solution up to the host mass: heavier than host
    K = 28.4329 * m / ((m1 + m * 9.546e-4)**(2 / 3)) / ((Pd / 365.25)**(1 / 3)) / np.sqrt(1 - e**2)
    span = (Q[sid]['t'].max() - Q[sid]['t'].min()) * 365.25; pc = lambda x: np.nanpercentile(x, [16, 50, 84])
    p16, p50, p84 = pc(Pd); M16, M50, M84 = pc(m); x = X.loc[sid]; lh = P.at[sid, 'l_h']
    gconf = np.isfinite(x.gaia_periodogram_period_d) and x.gaia_periodogram_log10_fap < -3 and (abs(np.log(x.gaia_periodogram_period_d / p50)) < 0.1 or (p84 > span and x.gaia_periodogram_period_d > 1500))
    fl = ('E' if np.mean(e > 0.8) > 0.16 else '') + ('L' if p84 > span else '') + ('Y' if 300 < p50 < 430 else '') + ('W' if lh > -7 else '') \
        + ('C' if RS['fixed'].at[sid, 'l_h'] > -6 and RS['none'].at[sid, 'l_h'] > -6 else '') + ('N' if isinstance(x.neighbour_within_10arcsec, str) and x.neighbour_within_10arcsec else '') \
        + ('V' if x.rvs_variable == 1 else '') + ('G' if not gconf and not (isinstance(x.known_planet, str) and x.known_planet) else '')
    typ = 'known planet' if isinstance(x.known_planet, str) and x.known_planet else ('planet' if M84 < 13 else 'unconstrained' if (M16 < 13 and M84 > 80) else 'planet or brown dwarf' if M16 < 13 else 'brown dwarf' if M84 <= 80 else 'brown dwarf or star' if M50 <= 80 else 'star')
    tau = float(np.nanmax(r['tau'])); s = S.loc[sid]
    rows.append(dict(gaia_dr4_source_id=sid, known_planet=x.known_planet if isinstance(x.known_planet, str) else '', ra=s.ra, dec=s.dec, G=round(s.phot_g_mean_mag, 2),
        dist_pc=round(1000 / s.parallax, 1), star_mass_msun=round(float(np.median(m1)), 2), period_d=p50, period_p16=p16, period_p84=p84,
        ecc=np.median(e), a0_mas=np.median(a0), companion_mass_mjup=M50, mass_p16=M16, mass_p84=M84, prob_below_13MJ=np.mean(m < 13), frac_heavier_than_host=np.mean(m >= 1e8),
        K_edge_on_ms=float(np.nanmedian(K)), log10_fap=lh, found=int(F.at[sid, 'found']), flags=fl, type=typ, excess_noise_orbit_mas=r['eps'],
        tau_max_steps=tau, n_steps=r.get('n_steps', NSTEP), ess=48 * (r.get('n_steps', NSTEP) - r.get('n_steps', NSTEP) // 3) / tau))
D = pd.DataFrame(rows).sort_values('companion_mass_mjup'); D.to_csv(OUT + '/candidates.csv', index=False, float_format='%.4g')
new = D[D.known_planet == '']; print(new.type.value_counts().to_string()); print(D[['gaia_dr4_source_id', 'period_d', 'companion_mass_mjup', 'mass_p16', 'mass_p84', 'found', 'flags', 'type']].round(2).to_string(index=False))

"""Colour correction for Gaia DR4 epoch astrometry of red stars (Ghavami 2026, Section 3, Eqs. 1-2 and Table 2).

    w_corr = w - beta_k(nu_eff) * colour_factor_al

colour_factor_al is the DR4 derivative dw/d(nu_eff) in mas*micrometre; beta_k is in inverse micrometres (an offset of the
effective wavenumber); k = time span of the transit: before 2016.0, 2016.0-2018.5, after 2018.5 (TCB years).
"""
import numpy as np

NU0 = 1.425                                   # inverse micrometres
C_K = np.array([0.0765, 0.0627, 0.2481])      # dimensionless
KNOTS = np.array([1.15, 1.20, 1.25, 1.30, 1.35, 1.40, 1.45])
TABLE = np.array([[-0.036, -0.014, -0.014],   # Table 2, beta_k in inverse micrometres
                  [0.0031, 0.0064, 0.0358],
                  [0.0117, 0.0087, 0.0444],
                  [0.0118, 0.0087, 0.0337],
                  [0.0072, 0.0077, 0.0169],
                  [0.0034, 0.0050, 0.0024],
                  [0.0, 0.0, 0.0]])

def span_index(t_year):
    """0, 1, 2 for transits before 2016.0, 2016.0-2018.5, after 2018.5 (t_year = calendar year, TCB)"""
    t = np.asarray(t_year)
    return np.where(t < 2016.0, 0, np.where(t < 2018.5, 1, 2))

def beta_formula(nu_eff):
    """Eq. 2: beta_k = c_k * max(0, nu0 - nu_eff); returns the three values (inverse micrometres)"""
    return C_K * max(NU0 - float(nu_eff), 0.0)

def beta_table(nu_eff):
    """Table 2, linear interpolation; zero at and above 1.45, the 1.15 value below 1.15"""
    v = float(nu_eff)
    if v >= KNOTS[-1]:
        return np.zeros(3)
    v = max(v, KNOTS[0])
    j = min(max(np.searchsorted(KNOTS, v) - 1, 0), len(KNOTS) - 2)
    f = (v - KNOTS[j]) / (KNOTS[j + 1] - KNOTS[j])
    return (1 - f) * TABLE[j] + f * TABLE[j + 1]

def correct(w, colour_factor_al, t_year, nu_eff, form='table'):
    """corrected along-scan positions (mas); w, colour_factor_al, t_year per transit (or per CCD)"""
    b = beta_table(nu_eff) if form == 'table' else beta_formula(nu_eff)
    return np.asarray(w) - b[span_index(t_year)] * np.asarray(colour_factor_al)

"""Radiative balance, thermal runaway threshold and closed-form estimates."""

import numpy as np
from scipy.optimize import brentq

SIGMA = 5.670374419e-8
H = 6.62607015e-34
C = 2.99792458e8
KB = 1.380649e-23
C1 = 2 * np.pi * H * C ** 2
C2 = H * C / KB


def blackbody(lam_um, T):
    """Spectral hemispherical emissive power E_b [W m^-2 um^-1]."""
    lam = np.asarray(lam_um)[..., None] * 1e-6
    T = np.asarray(T)[None, ...] if np.ndim(lam_um) else np.asarray(T)
    x = np.clip(C2 / (lam * T), None, 700.0)
    return C1 / lam ** 5 / np.expm1(x) * 1e-6


def total_emissivity(lam_um, eps_lam, T):
    """Total emissivity for a spectral emissivity on a wavelength grid.

    Outside the grid: zero below, last value above (long-wave tail).
    """
    T = np.atleast_1d(np.asarray(T, dtype=float))
    lam = np.asarray(lam_um)
    eb = blackbody(lam, T)
    inside = np.trapezoid(eps_lam[:, None] * eb, lam, axis=0)
    # analytic long-wave tail: integral of E_b beyond lam_max ~ Rayleigh-Jeans
    lmax = lam[-1] * 1e-6
    tail = 2 * np.pi * C * KB * T / (3 * lmax ** 3)
    return (inside + eps_lam[-1] * tail) / (SIGMA * T ** 4)


def runaway_point(T, p_rad, absorptance):
    """Linear-absorption runaway for a film heating up from cold.

    I_c is the first local maximum of P_rad/A along increasing T: beyond it
    the film cannot find an equilibrium before reaching temperatures where
    any later maximum (e.g. saturation of an activated absorber) is moot.
    """
    ratio = p_rad / absorptance
    down = np.where(np.diff(ratio) < 0)[0]
    if len(down) == 0:
        return np.inf, T[-1]
    k = int(down[0])
    if k == 0:
        return ratio[0], T[0]
    # parabolic refinement in log T
    x = np.log(T[k - 1:k + 2])
    y = np.log(ratio[k - 1:k + 2])
    a, b, c = np.polyfit(x, y, 2)
    xm = -b / (2 * a)
    return float(np.exp(np.polyval((a, b, c), xm))), float(np.exp(xm))


def critical_intensity(T, p_rad, a_lin, a_tpa=None):
    """Largest intensity with a reachable equilibrium.

    a_lin(T) linear absorptance, a_tpa(T) coefficient so that the
    nonlinear part is I * a_tpa (absorptance grows linearly with I).
    """
    if a_tpa is None:
        return runaway_point(T, p_rad, a_lin)[0]

    def margin(i):
        return np.max(p_rad - i * a_lin - i ** 2 * a_tpa)

    i_hi = runaway_point(T, p_rad, a_lin)[0]
    if margin(i_hi) >= 0:
        return i_hi
    return brentq(lambda i: margin(i) - 1e-12 * np.max(p_rad), 0.0, i_hi, rtol=1e-6)


def equilibrium(T, p_rad, a_tot, intensity):
    """Lowest equilibrium temperature at a given intensity (nan if none)."""
    f = intensity * a_tot - p_rad
    idx = np.where((f[:-1] > 0) & (f[1:] <= 0))[0]
    if len(idx) == 0:
        return np.nan
    k = idx[0]
    return float(T[k] - f[k] * (T[k + 1] - T[k]) / (f[k + 1] - f[k]))


# --- closed-form results (constant emissivity) ------------------------------

def tc_exponential(t_star):
    """A ~ exp(T/T*): tangency gives T_c = 4 T*."""
    return 4.0 * t_star


def tc_arrhenius(ratio, theta, chi_eps=0.0):
    """A = A_flat + A_act exp(-theta/T), eps ~ T^chi_eps.

    Solves  ratio * exp(-theta/T) = m T / (theta - m T),  m = 4 + chi_eps,
    for the runaway temperature. ratio = A_act / A_flat.
    """
    m = 4.0 + chi_eps

    def g(T):
        return np.log(ratio) - theta / T - np.log(m * T / (theta - m * T))

    t_hi = theta / m * (1 - 1e-9)
    grid = np.linspace(theta / 200.0, t_hi, 4000)
    k = int(np.argmax(g(grid)))
    if g(grid[k]) <= 0:
        return np.inf  # activated term never reaches the threshold share
    return brentq(g, theta / 400.0, grid[k])


def tc_arrhenius_approx(ratio, theta, chi_eps=0.0):
    """Leading-order logarithmic law  T_c ~ theta / ln(ratio * theta / (m T_c))
    iterated twice from T_c = theta / ln(ratio)."""
    m = 4.0 + chi_eps
    t = theta / np.log(ratio)
    for _ in range(3):
        t = theta / (np.log(ratio) + np.log((theta - m * t) / (m * t)))
    return t


def ic_arrhenius(ratio, theta, a_flat, eps_sum, chi_eps=0.0):
    tc = tc_arrhenius(ratio, theta, chi_eps)
    if not np.isfinite(tc):
        return np.inf, np.inf
    m = 4.0 + chi_eps
    return SIGMA * eps_sum * tc ** 4 * (theta - m * tc) / (a_flat * theta), tc

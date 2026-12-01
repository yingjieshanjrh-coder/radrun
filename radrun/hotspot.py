"""Dust-induced hotspots on a radiatively cooled membrane.

Axisymmetric heat balance per unit area
    C dT/dt = G (1/r) d/dr(r dT/dr) + I A(T) - P_rad(T) + q(r)
with sheet conductance G = sum(kappa_i d_i) and an absorbing disk of radius
a carrying q = I * Q inside r < a.
"""

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import interp1d
from scipy.optimize import brentq
from scipy.sparse import diags

EULER_GAMMA = 0.5772156649015329

# in-plane conductivity (W/m/K), density (g/cm^3), and either a linear
# absorption coefficient (cm^-1) or a fixed absorptance per layer.
SPREADERS = {
    "hBN":      dict(kappa=400.0, rho=2.10, alpha=1e-2),
    "BAs":      dict(kappa=1300.0, rho=5.22, alpha=1e-2),
    "diamond":  dict(kappa=2200.0, rho=3.51, alpha=1e-2),
    "graphene": dict(kappa=5300.0, rho=2.20, layer=0.335e-3, a_layer=0.023),
}


class Background:
    """A(T), P_rad(T) and heat capacity of a uniform membrane."""

    def __init__(self, T, absorptance, p_rad, heat_cap=0.8, extra_abs=0.0):
        self.T = T
        self._A = interp1d(T, absorptance + extra_abs, fill_value="extrapolate")
        self._P = interp1d(T, p_rad, fill_value="extrapolate")
        self.cap = heat_cap  # J m^-2 K^-1

    def A(self, T):
        return self._A(np.clip(T, self.T[0], self.T[-1]))

    def P(self, T):
        return self._P(np.clip(T, self.T[0], self.T[-1]))

    def roots(self, intensity):
        """Stable (lower) and unstable (upper) uniform equilibria."""
        f = intensity * self.A(self.T) - self.P(self.T)
        s = np.where(np.diff(np.sign(f)) != 0)[0]
        r = [brentq(lambda t: intensity * self.A(t) - self.P(t), self.T[k], self.T[k + 1])
             for k in s]
        lo = r[0] if r else np.nan
        hi = r[1] if len(r) > 1 else np.inf
        return lo, hi

    def stiffness(self, T, intensity, h=1.0):
        dP = (self.P(T + h) - self.P(T - h)) / (2 * h)
        dA = (self.A(T + h) - self.A(T - h)) / (2 * h)
        return dP - intensity * dA


def center_rise_linear(q0, a, G, K):
    """Linearised centre temperature rise for a uniform disk source (a << L)."""
    L = np.sqrt(G / K)
    return q0 * a ** 2 / (2 * G) * (np.log(2 * L / a) - EULER_GAMMA + 0.5)


def g_min_estimate(q0, a, K, dT_allow):
    """Sheet conductance at which the linear centre rise equals dT_allow."""
    G = q0 * a ** 2 / (2 * dT_allow) * 10.0
    for _ in range(50):
        L = np.sqrt(G / K)
        G_new = q0 * a ** 2 / (2 * dT_allow) * (np.log(2 * L / a) - EULER_GAMMA + 0.5)
        if abs(G_new - G) < 1e-10 * G:
            break
        G = G_new
    return G


def simulate(bg, intensity, G, a, Q=1.0, r_out=None, n=220, t_end=None,
             t_fail=2500.0):
    """Transient hotspot from the uniform equilibrium. Returns (r, T, ok)."""
    t0, _ = bg.roots(intensity)
    K = bg.stiffness(t0, intensity)
    L = np.sqrt(G / K)
    r_out = 20 * L if r_out is None else r_out
    faces = np.concatenate(([0.0], np.geomspace(a / 20, r_out, n)))
    rc = 0.5 * (faces[1:] + faces[:-1])
    area = 0.5 * (faces[1:] ** 2 - faces[:-1] ** 2)
    cond = G * faces[1:-1] / np.diff(rc)
    frac = np.clip((a ** 2 - faces[:-1] ** 2) / (faces[1:] ** 2 - faces[:-1] ** 2), 0, 1)
    q = intensity * Q * frac
    main = np.zeros(n)
    main[:-1] -= cond
    main[1:] -= cond
    lap = diags([main, cond, cond], [0, -1, 1]).tocsr()
    lap = diags(1.0 / area) @ lap

    def rhs(_, T):
        T = T.copy()
        T[-1] = t0
        d = lap @ T + intensity * bg.A(T) - bg.P(T) + q
        d[-1] = 0.0
        return d / bg.cap

    def blow(_, T):
        return t_fail - T.max()
    blow.terminal = True

    tau = bg.cap / K
    t_end = 60 * tau if t_end is None else t_end
    sol = solve_ivp(rhs, (0, t_end), np.full(n, t0), method="BDF",
                    events=blow, rtol=1e-6, atol=1e-3,
                    jac_sparsity=diags([1.0, 1.0, 1.0], [-1, 0, 1], shape=(n, n)))
    ok = sol.status == 0 and sol.y[:, -1].max() < t_fail
    return rc, sol.y[:, -1], ok


def g_critical(bg, intensity, a, Q=1.0, g_lo=1e-9, g_hi=1e-3, iters=18):
    """Bisection (in log G) for the smallest sheet conductance without runaway."""
    if not simulate(bg, intensity, g_hi, a, Q)[2]:
        return np.inf
    if simulate(bg, intensity, g_lo, a, Q)[2]:
        return g_lo
    for _ in range(iters):
        g = np.sqrt(g_lo * g_hi)
        if simulate(bg, intensity, g, a, Q)[2]:
            g_hi = g
        else:
            g_lo = g
    return np.sqrt(g_lo * g_hi)

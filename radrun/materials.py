"""Optical constants and absorption models.

Near-infrared (laser band) indices use Sellmeier fits; mid/far-infrared
permittivities use phonon oscillator fits. The two regimes are only ever
evaluated separately (laser absorption vs. thermal emission), so the
piecewise description does not need to be continuous.

References
----------
Si    : Chandler-Horowitz & Amirtharaj, J. Appl. Phys. 97, 123526 (2005)
SiO2  : Malitson, JOSA 55, 1205 (1965); IR Lorentz set from
        arXiv:1510.01635, App. B
Si3N4 : Luke et al., Opt. Lett. 40, 4823 (2015); IR from
        Cataldo et al., Opt. Lett. 37, 4200 (2012) (low-stress SiN)
TiO2  : DeVore, JOSA 41, 416 (1951) (rutile, ordinary);
        IR from Schoche et al., J. Appl. Phys. 113, 164102 (2013)
hBN   : Caldwell et al., Nat. Commun. 5, 5221 (2014)
Si absorption vs T : two anchor points quoted by Holdman et al.,
        Adv. Opt. Mater. 10, 2102835 (2022)
"""

import numpy as np

CM_PER_UM = 1e-4
MEV_PER_CM = 0.12398419843320026  # 1 cm^-1 in meV


def _sellmeier(lam_um, B, C):
    l2 = lam_um ** 2
    n2 = 1.0 + sum(b * l2 / (l2 - c ** 2) for b, c in zip(B, C))
    return np.sqrt(n2)


def n_si(lam_um):
    lam_c = np.clip(lam_um, 1.36, 11.0)
    l2 = lam_c ** 2
    return np.sqrt(11.67316 + 1.0 / l2 + 0.004482633 / (l2 - 1.108205 ** 2))


def n_sio2(lam_um):
    return _sellmeier(lam_um, (0.6961663, 0.4079426, 0.8974794),
                      (0.0684043, 0.1162414, 9.896161))


def n_sin(lam_um):
    return _sellmeier(lam_um, (3.0249, 40314.0), (0.1353406, 1239.842))


def n_tio2(lam_um):
    return np.sqrt(5.913 + 0.2441 / (lam_um ** 2 - 0.0803))


def _tolo(nu, einf, w_to, w_lo, g_to, g_lo=None):
    if g_lo is None:
        g_lo = g_to
    eps = np.full_like(nu, einf, dtype=complex)
    for wt, wl, gt, gl in zip(np.atleast_1d(w_to), np.atleast_1d(w_lo),
                              np.atleast_1d(g_to), np.atleast_1d(g_lo)):
        eps *= (wl ** 2 - nu ** 2 - 1j * gl * nu) / (wt ** 2 - nu ** 2 - 1j * gt * nu)
    return eps


def eps_hbn(nu):
    """Uniaxial hBN, optic axis along the stack normal. Returns (eps_o, eps_e)."""
    eo = _tolo(nu, 4.87, 1370.0, 1610.0, 5.0)
    ee = _tolo(nu, 2.95, 780.0, 830.0, 4.0)
    return eo, ee


def n_hbn(lam_um):
    nu = 1e4 / np.asarray(lam_um, dtype=float)
    eo, _ = eps_hbn(nu)
    return np.sqrt(eo.real)


def eps_sio2_ir(nu):
    w = nu * MEV_PER_CM
    osc = ((142.0, 812.0, 7.4), (133.0, 7832.0, 5.4), (100.0, 537.0, 4.0),
           (57.0, 3226.0, 6.2), (47.0, 1069.0, 24.5))
    eps = np.full_like(w, 2.3, dtype=complex)
    for w0, s2, g in osc:
        eps += s2 / (w0 ** 2 - w ** 2 - 1j * g * w)
    return eps


def eps_sin_ir(nu):
    thz_to_cm = 1e12 / 2.99792458e10
    eps_steps = (7.582, 6.754, 6.601, 5.430, 4.601, 4.562)
    w_t = np.array((13.913, 15.053, 24.521, 26.440, 31.724)) * thz_to_cm
    gam = np.array((5.810, 6.436, 2.751, 3.482, 5.948)) * thz_to_cm
    a = (0.0001, 0.3427, 0.0006, 0.0002, 0.0080)
    eps = np.full_like(nu, eps_steps[-1], dtype=complex)
    for j in range(5):
        de = eps_steps[j] - eps_steps[j + 1]
        x = (w_t[j] ** 2 - nu ** 2) / (nu * gam[j])
        g_eff = gam[j] * np.exp(-a[j] * x ** 2)
        eps += de * w_t[j] ** 2 / (w_t[j] ** 2 - nu ** 2 - 1j * nu * g_eff)
    return eps


def eps_tio2_ir(nu):
    # TO broadenings are used for the LO poles as well: unequal LO/TO
    # damping in the factorised form leaves a spurious loss tail at short
    # wavelengths that would masquerade as near-IR emission.
    return _tolo(nu, 5.96, (188.6, 379.3, 500.5), (365.7, 444.9, 829.6),
                 (14.7, 19.3, 22.4))


def eps_si_ir(nu):
    lam = 1e4 / nu
    return n_si(lam) ** 2 + 0j


class Material:
    """Container for one film material.

    alpha(T) [cm^-1] in the laser band is
        a_floor * exp((T - 300)/t_star) + a_act * exp(-theta/T)
    The first term is a weakly activated extrinsic floor, the second an
    Arrhenius (band-tail / free-carrier) contribution.
    """

    def __init__(self, name, n_nir, eps_ir, rho, kappa, a_floor=1e-2,
                 t_star=np.inf, a_act=0.0, theta=0.0, beta_tpa=0.0,
                 uniaxial=False):
        self.name = name
        self.n_nir = n_nir
        self.eps_ir = eps_ir
        self.rho = rho            # g/cm^3
        self.kappa = kappa        # W/m/K, in-plane
        self.a_floor = a_floor
        self.t_star = t_star
        self.a_act = a_act
        self.theta = theta
        self.beta_tpa = beta_tpa  # cm/GW
        self.uniaxial = uniaxial

    def eps_ir_tensor(self, nu):
        e = self.eps_ir(nu)
        if self.uniaxial:
            return e
        return e, e

    def alpha(self, T):
        T = np.asarray(T, dtype=float)
        a = self.a_floor * np.exp((T - 300.0) / self.t_star)
        if self.a_act > 0:
            a = a + self.a_act * np.exp(-self.theta / T)
        return a

    def dalpha_dT(self, T):
        T = np.asarray(T, dtype=float)
        d = self.a_floor * np.exp((T - 300.0) / self.t_star) / self.t_star
        if self.a_act > 0:
            d = d + self.a_act * np.exp(-self.theta / T) * self.theta / T ** 2
        return d

    def copy(self, **kw):
        m = Material(self.name, self.n_nir, self.eps_ir, self.rho, self.kappa,
                     self.a_floor, self.t_star, self.a_act, self.theta,
                     self.beta_tpa, self.uniaxial)
        for k, v in kw.items():
            setattr(m, k, v)
        return m


def si_arrhenius():
    """Calibrate alpha_Si(T) = a1 exp(-theta/T) to 4.5 cm^-1 at 800 K and a
    value six decades lower at 300 K (1.55 um)."""
    theta = np.log(1e6) / (1.0 / 300.0 - 1.0 / 800.0)
    a1 = 4.5 * np.exp(theta / 800.0)
    return a1, theta


_A1, _THETA = si_arrhenius()


def library(a_floor=1e-2, t_star=400.0):
    """Default material set. a_floor and t_star apply to the wide-gap films."""
    return {
        "Si": Material("Si", n_si, eps_si_ir, 2.33, 150.0, a_floor=a_floor,
                       t_star=np.inf, a_act=_A1, theta=_THETA, beta_tpa=1.35),
        "SiO2": Material("SiO2", n_sio2, eps_sio2_ir, 2.20, 1.4,
                         a_floor=a_floor, t_star=t_star),
        "SiN": Material("SiN", n_sin, eps_sin_ir, 3.10, 3.0,
                        a_floor=a_floor, t_star=t_star),
        "TiO2": Material("TiO2", n_tio2, eps_tio2_ir, 4.23, 8.0,
                         a_floor=a_floor, t_star=t_star),
        "hBN": Material("hBN", n_hbn, eps_hbn, 2.10, 400.0,
                        a_floor=a_floor, t_star=t_star, uniaxial=True),
    }

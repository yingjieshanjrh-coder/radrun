"""A free-standing multilayer under intense illumination."""

import numpy as np

from . import optics, thermal

I_TO_GW_CM2 = 1e-13  # W/m^2 -> GW/cm^2


class Stack:
    def __init__(self, layers, lam_band=(1.55,), lam_ir=None, n_t=700,
                 t_range=(150.0, 3000.0)):
        """layers : list of (Material, thickness_um), illuminated side first."""
        self.layers = [(m, float(d)) for m, d in layers if d > 0]
        self.mats = [m for m, _ in self.layers]
        self.d = np.array([d for _, d in self.layers])
        self.lam_band = np.atleast_1d(np.asarray(lam_band, dtype=float))
        self.lam_ir = np.geomspace(1.9, 120.0, 260) if lam_ir is None else lam_ir
        self.T = np.geomspace(t_range[0], t_range[1], n_t)
        self._band()
        self._emission()

    # optics ---------------------------------------------------------------
    def _band(self):
        nb = len(self.lam_band)
        self.R = np.empty(nb)
        self.g1 = np.empty((nb, len(self.d)))
        self.g2 = np.empty((nb, len(self.d)))
        for k, lam in enumerate(self.lam_band):
            n = [m.n_nir(lam) for m in self.mats]
            r, *_ = optics.rt([(x ** 2, x ** 2) for x in n], self.d, lam)
            self.R[k] = abs(r) ** 2
            self.g1[k], self.g2[k] = optics.field_weights(n, self.d, lam)

    def _emission(self):
        nu = 1e4 / self.lam_ir
        eps = [m.eps_ir_tensor(nu) for m in self.mats]
        ef, eb = optics.hemispherical_absorptance(eps, self.d, self.lam_ir)
        self.eps_front, self.eps_back = ef, eb
        self.eps_sum_lam = ef + eb
        self.eps_sum = thermal.total_emissivity(self.lam_ir, self.eps_sum_lam, self.T)
        self.p_rad = thermal.SIGMA * self.eps_sum * self.T ** 4

    # derived quantities ---------------------------------------------------
    @property
    def areal_density(self):
        """g/m^2"""
        return float(sum(m.rho * d for m, d in self.layers))  # g/cm^3 * um = g/m^2

    def layer_absorptance(self, k=0, T=None):
        """Linear absorptance per layer, shape (n_layers, n_T)."""
        T = self.T if T is None else np.atleast_1d(T)
        a = np.array([m.alpha(T) for m in self.mats])
        return a * (self.d * 1e-4 * self.g1[k])[:, None]

    def absorptance(self, k=0, T=None):
        return self.layer_absorptance(k, T).sum(axis=0)

    def tpa_coefficient(self, k=0):
        """B such that nonlinear absorptance = B * I (I in W/m^2)."""
        beta = np.array([m.beta_tpa for m in self.mats])
        return float(np.sum(beta * I_TO_GW_CM2 * self.d * 1e-4 * self.g2[k]))

    def chi_absorption(self, k=0):
        """d ln A / d ln T and the per-layer absorption shares."""
        a = np.array([m.alpha(self.T) for m in self.mats])
        da = np.array([m.dalpha_dT(self.T) for m in self.mats])
        w = (self.d * 1e-4 * self.g1[k])[:, None]
        A = (a * w).sum(0)
        shares = a * w / A
        chi_i = da * self.T / a
        return (shares * chi_i).sum(0), shares, chi_i

    def chi_emission(self):
        return np.gradient(np.log(self.eps_sum), np.log(self.T))

    def critical(self, tpa=True):
        """Runaway intensity (W/m^2) minimised over the band, plus T_c."""
        ic, tc = np.inf, np.nan
        for k in range(len(self.lam_band)):
            A = self.absorptance(k)
            if tpa and self.tpa_coefficient(k) > 0:
                i_k = thermal.critical_intensity(self.T, self.p_rad, A,
                                                 self.tpa_coefficient(k) * np.ones_like(A))
                t_k = thermal.runaway_point(self.T, self.p_rad, A + i_k * self.tpa_coefficient(k))[1]
            else:
                i_k, t_k = thermal.runaway_point(self.T, self.p_rad, A)
            if i_k < ic:
                ic, tc = i_k, t_k
        return ic, tc

    def equilibrium(self, intensity, k=0):
        A = self.absorptance(k) + intensity * self.tpa_coefficient(k)
        return thermal.equilibrium(self.T, self.p_rad, A, intensity)

    def describe(self):
        return " / ".join(f"{m.name} {1e3 * d:.0f} nm" for m, d in self.layers)

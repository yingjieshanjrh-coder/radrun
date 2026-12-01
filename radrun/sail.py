"""Relativistic laser-sail kinematics."""

import numpy as np

from .stack import Stack

C = 2.99792458e8


def doppler_band(lam0, beta_f, n=24):
    beta = np.linspace(0.0, beta_f, n)
    return beta, lam0 * np.sqrt((1 + beta) / (1 - beta))


def accel_integral(beta, refl):
    """int_0^beta_f h(beta)/R d beta,  h = gamma beta / (1-beta)^2."""
    h = beta / np.sqrt(1 - beta ** 2) / (1 - beta) ** 2
    return np.trapezoid(h / refl, beta)


def accel_distance(m_total_kg, area_m2, intensity, integral):
    """Distance (m) to reach beta_f at constant intensity on the sail."""
    return m_total_kg * C ** 3 / (2 * intensity * area_m2) * integral


class SailCase:
    """Starshot-like reference: 10 m^2 sail, 1 g payload, beta_f = 0.2."""

    def __init__(self, lam0=1.55, beta_f=0.2, area=10.0, payload_g=1.0,
                 n_band=16, margin=1.0, p_beam=None):
        self.lam0 = lam0
        self.beta, self.lam = doppler_band(lam0, beta_f, n_band)
        self.area = area
        self.payload = payload_g * 1e-3
        self.margin = margin
        self.p_beam = p_beam  # optional cap on intensity from beam power (W)

    def evaluate(self, layers, tpa=True):
        st = Stack(layers, lam_band=self.lam)
        integ = accel_integral(self.beta, st.R)
        m_tot = st.areal_density * 1e-3 * self.area + self.payload
        ic, tc = st.critical(tpa=tpa)
        i_op = ic / self.margin
        if self.p_beam is not None:
            i_op = min(i_op, self.p_beam / self.area)
        dist = accel_distance(m_tot, self.area, i_op, integ) if np.isfinite(i_op) else 0.0
        return dict(stack=st, R_mean=float(st.R.mean()), integral=integ,
                    sigma=st.areal_density, I_c=ic, T_c=tc, I_op=i_op,
                    D=dist, m_total=m_tot)

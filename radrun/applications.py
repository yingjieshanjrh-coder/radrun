"""The runaway criterion applied outside laser sails."""

import numpy as np

from .stack import Stack
from .thermal import SIGMA

SOLAR_CONSTANT = 1361.0  # W/m^2 at 1 au


def quarter_wave_mirror(lib, hi, lo, pairs, lam0, cap_lo=True, substrate=None):
    """(HL)^N H free-standing quarter-wave mirror, optionally on a substrate layer."""
    nh = lib[hi].n_nir(lam0)
    nl = lib[lo].n_nir(lam0)
    layers = []
    for _ in range(pairs):
        layers += [(lib[hi], lam0 / (4 * nh)), (lib[lo], lam0 / (4 * nl))]
    if cap_lo:
        layers.append((lib[hi], lam0 / (4 * nh)))
    if substrate is not None:
        layers.append(substrate)
    return layers


def relay_mirror_limit(lib, hi, lo, pairs, lam0=1.064, substrate=None):
    st = Stack(quarter_wave_mirror(lib, hi, lo, pairs, lam0, substrate=substrate),
               lam_band=(lam0,))
    ic, tc = st.critical()
    return dict(I_c=ic, T_c=tc, R=float(st.R[0]), sigma=st.areal_density,
                A300=float(st.absorptance(0, 300.0)[0]), stack=st)


def metal_absorptance(T, a300, tcr=3.9e-3):
    """Hagen-Rubens scaling A ~ sqrt(rho_e), rho_e linear in T."""
    return a300 * np.sqrt(1.0 + tcr * (np.asarray(T) - 300.0))


def solar_sail_perihelion(T_max, a300, eps_front, eps_back, tcr=3.9e-3):
    """Closest approach (au) at which a metal-faced sail reaches T_max.
    Front faces the Sun; absorbed solar flux balanced by two-sided emission."""
    A = metal_absorptance(T_max, a300, tcr)
    return np.sqrt(SOLAR_CONSTANT * A / (SIGMA * (eps_front + eps_back) * T_max ** 4))


def chi_metal(T, tcr=3.9e-3):
    T = np.asarray(T, dtype=float)
    return 0.5 * tcr * T / (1.0 + tcr * (T - 300.0))

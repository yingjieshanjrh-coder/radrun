import numpy as np

from radrun import optics
from radrun.materials import library

LIB = library()


def test_single_slab_matches_airy():
    n, d, lam = 2.0, 0.3, 1.55
    *_, R, T, A = optics.rt([(n ** 2, n ** 2)], [d], lam)
    r01 = (1 - n) / (1 + n)
    phi = 4 * np.pi * n * d / lam
    r = r01 * (1 - np.exp(1j * phi)) / (1 - r01 ** 2 * np.exp(1j * phi))
    assert np.isclose(R, abs(r) ** 2)
    assert np.isclose(R + T, 1.0)


def test_energy_conservation_oblique_uniaxial():
    nu = np.array([800.0, 1200.0, 1500.0])
    eps = LIB["hBN"].eps_ir_tensor(nu)
    for pol in "sp":
        *_, R, T, A = optics.rt([eps], [0.3], 1e4 / nu, 0.4, pol)
        assert np.all(A > -1e-12) and np.all(R + T + A <= 1 + 1e-12)


def test_weak_absorption_weights():
    lam = 1.7
    n = [LIB["SiN"].n_nir(lam), LIB["Si"].n_nir(lam), LIB["SiN"].n_nir(lam)]
    d = [0.15, 0.07, 0.2]
    g1, _ = optics.field_weights(n, d, lam, npts=1500)
    alpha = np.array([0.0, 2.0, 0.0])  # cm^-1, Si only
    kap = alpha * lam * 1e-4 / (4 * np.pi)
    nn = [ni + 1j * ki for ni, ki in zip(n, kap)]
    *_, A = optics.rt([(x ** 2, x ** 2) for x in nn], d, lam)
    assert np.isclose(A, np.sum(alpha * np.array(d) * 1e-4 * g1), rtol=1e-3)


def test_kirchhoff_symmetric_stack():
    lam = np.geomspace(3, 40, 30)
    nu = 1e4 / lam
    eps = [LIB["SiN"].eps_ir_tensor(nu)] * 2
    ef, eb = optics.hemispherical_absorptance(eps, [0.1, 0.1], lam)
    assert np.allclose(ef, eb)
    assert np.all((ef >= 0) & (ef <= 1))

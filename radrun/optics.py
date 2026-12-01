"""Transfer-matrix optics for free-standing planar stacks in vacuum.

Characteristic-matrix form acting on tangential (E, H). Layers may be
uniaxial with the optic axis along the stack normal. All lengths in um.
"""

import numpy as np


def _admittance(eo, ee, kx2, pol):
    if pol == "s":
        kz = np.sqrt(eo - kx2 + 0j)
        q = kz
    else:
        kz = np.sqrt(eo - eo / ee * kx2 + 0j)
        q = eo / kz
    return kz, q


def rt(eps_layers, d_layers, lam, mu=1.0, pol="s"):
    """Amplitude r, t and power R, T, A for incidence from vacuum.

    eps_layers : list of (eps_o, eps_e), each broadcastable against lam/mu
    d_layers   : thicknesses (um)
    lam        : wavelength(s) (um)
    mu         : cos(theta) in vacuum
    """
    lam = np.asarray(lam, dtype=float)
    mu = np.asarray(mu, dtype=float)
    k0 = 2 * np.pi / lam
    kx2 = 1.0 - mu ** 2
    shape = np.broadcast(lam, mu).shape
    m11 = np.ones(shape, complex)
    m12 = np.zeros(shape, complex)
    m21 = np.zeros(shape, complex)
    m22 = np.ones(shape, complex)
    for (eo, ee), d in zip(eps_layers, d_layers):
        kz, q = _admittance(eo, ee, kx2, pol)
        delta = k0 * kz * d
        c, s = np.cos(delta), np.sin(delta)
        a11, a12, a21, a22 = c, -1j * s / q, -1j * q * s, c
        m11, m12, m21, m22 = (m11 * a11 + m12 * a21, m11 * a12 + m12 * a22,
                              m21 * a11 + m22 * a21, m21 * a12 + m22 * a22)
    q0 = mu if pol == "s" else 1.0 / mu
    B = m11 + m12 * q0
    C = m21 + m22 * q0
    r = (q0 * B - C) / (q0 * B + C)
    t = 2 * q0 / (q0 * B + C)
    R = np.abs(r) ** 2
    T = np.abs(t) ** 2
    return r, t, R, T, 1.0 - R - T


def normal_fields(n_layers, d_layers, lam, npts=200):
    """|E/E0|^2 sampled inside each layer at normal incidence.

    Returns (r, t, list of z arrays, list of |E|^2 arrays). z is measured
    from the illuminated surface.
    """
    k0 = 2 * np.pi / lam
    eps = [(n ** 2, n ** 2) for n in n_layers]
    r, t, *_ = rt(eps, d_layers, lam)
    # field just outside the exit face: E = t, H = t (vacuum, normalised)
    E, H = complex(t), complex(t)
    zs, fields = [], []
    z_right = float(np.sum(d_layers))
    for n, d in zip(n_layers[::-1], d_layers[::-1]):
        x = np.linspace(0.0, d, npts)       # distance back from right face
        delta = k0 * n * x
        Ex = np.cos(delta) * E - 1j * np.sin(delta) / n * H
        zs.append(z_right - x[::-1])
        fields.append(np.abs(Ex[::-1]) ** 2)
        dl = k0 * n * d
        E, H = (np.cos(dl) * E - 1j * np.sin(dl) / n * H,
                -1j * n * np.sin(dl) * E + np.cos(dl) * H)
        z_right -= d
    return r, t, zs[::-1], fields[::-1]


def field_weights(n_layers, d_layers, lam, npts=200):
    """Per-layer weights G1_i = n_i <|E|^2>_i and G2_i = n_i^2 <|E|^4>_i.

    Weak absorption in layer i then contributes alpha_i * d_i * G1_i to the
    absorptance, and two-photon absorption beta_i * I * d_i * G2_i.
    """
    _, _, _, f = normal_fields(n_layers, d_layers, lam, npts)
    n = np.real(np.asarray(n_layers))
    g1 = np.array([ni * np.trapezoid(fi, dx=1.0) / (len(fi) - 1) for ni, fi in zip(n, f)])
    g2 = np.array([ni ** 2 * np.trapezoid(fi ** 2, dx=1.0) / (len(fi) - 1) for ni, fi in zip(n, f)])
    return g1, g2


_MU, _WMU = np.polynomial.legendre.leggauss(16)
_MU = 0.5 * (_MU + 1.0)
_WMU = 0.5 * _WMU


def hemispherical_absorptance(eps_layers, d_layers, lam):
    """Hemispherical spectral absorptance from the front and back sides,
    averaged over polarisation. lam is a 1-D array (um)."""
    lam = np.asarray(lam)[:, None]
    mu = _MU[None, :]
    out = []
    for order in (slice(None), slice(None, None, -1)):
        e_l = [(eo[:, None] if np.ndim(eo) else eo, ee[:, None] if np.ndim(ee) else ee)
               for eo, ee in eps_layers[order]]
        d_l = list(d_layers[order])
        a = 0.0
        for pol in ("s", "p"):
            *_, A = rt(e_l, d_l, lam, mu, pol)
            a = a + 0.5 * A
        out.append(2.0 * np.sum(a * mu * _WMU[None, :], axis=1))
    return out[0], out[1]

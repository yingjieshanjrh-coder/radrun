import numpy as np

from radrun import thermal
from radrun import hotspot as hs


def test_exponential_runaway_at_4tstar():
    T = np.geomspace(100, 5000, 4000)
    t_star = 350.0
    p = thermal.SIGMA * 0.5 * T ** 4
    a = 1e-7 * np.exp((T - 300) / t_star)
    _, tc = thermal.runaway_point(T, p, a)
    assert abs(tc - 4 * t_star) / (4 * t_star) < 2e-3


def test_arrhenius_closed_form():
    T = np.geomspace(100, 3000, 6000)
    theta, a_f, eps = 6630.0, 1e-7, 0.3
    p = thermal.SIGMA * eps * T ** 4
    for ratio in (1e4, 1e6, 1e8):
        a = a_f * (1 + ratio * np.exp(-theta / T))
        ic_num, tc_num = thermal.runaway_point(T, p, a)
        ic, tc = thermal.ic_arrhenius(ratio, theta, a_f, eps)
        assert abs(tc - tc_num) / tc < 2e-3
        assert abs(ic - ic_num) / ic < 2e-3
        assert abs(thermal.tc_arrhenius_approx(ratio, theta) - tc) / tc < 1e-2


def test_hotspot_linear_limit():
    T = np.geomspace(150, 3000, 800)
    p = thermal.SIGMA * 0.3 * T ** 4
    a = 1e-7 * np.ones_like(T)
    bg = hs.Background(T, a, p, heat_cap=0.5)
    intensity = 2e9
    t0, _ = bg.roots(intensity)
    K = bg.stiffness(t0, intensity)
    G, rad = 2e-4, 0.5e-6
    _, Tn, ok = hs.simulate(bg, intensity, G, rad, n=300)
    assert ok
    lin = hs.center_rise_linear(intensity, rad, G, K)
    assert abs((Tn.max() - t0) - lin) / lin < 0.03

"""Thickness optimisation for fixed layer sequences."""

import numpy as np
from scipy.optimize import differential_evolution

from .materials import library
from .sail import SailCase

# layer sequences (illuminated side first) and thickness bounds in um
ARCHITECTURES = {
    "SiN":            [("SiN", 0.02, 0.8)],
    "TiO2":           [("TiO2", 0.02, 0.6)],
    "Si/SiO2":        [("Si", 0.01, 0.2), ("SiO2", 0.0, 0.8)],
    "TiO2/SiO2":      [("TiO2", 0.02, 0.4), ("SiO2", 0.0, 0.8)],
    "Si/SiN":         [("Si", 0.01, 0.2), ("SiN", 0.0, 0.8)],
    "SiN/Si/SiN":     [("SiN", 0.0, 0.5), ("Si", 0.01, 0.2), ("SiN", 0.0, 0.5)],
    "TiO2/SiN":       [("TiO2", 0.02, 0.4), ("SiN", 0.0, 0.8)],
    "hBN/TiO2/SiN":   [("hBN", 0.0, 0.05), ("TiO2", 0.02, 0.4), ("SiN", 0.0, 0.8)],
    "hBN/SiN/Si/SiN": [("hBN", 0.0, 0.05), ("SiN", 0.0, 0.5), ("Si", 0.01, 0.2),
                       ("SiN", 0.0, 0.5)],
}


def build(arch, x, lib):
    return [(lib[name], max(d, 0.0) if d > 1e-3 else 0.0)
            for (name, _, _), d in zip(ARCHITECTURES[arch], x)]


def optimise(arch, case=None, lib=None, seed=1, maxiter=80, popsize=12,
             objective="D"):
    lib = library() if lib is None else lib
    case = SailCase(n_band=12, p_beam=100e9) if case is None else case
    bounds = [(lo, hi) for _, lo, hi in ARCHITECTURES[arch]]

    def f(x):
        r = case.evaluate(build(arch, x, lib))
        if objective == "D":
            return np.log(r["D"]) if r["D"] > 0 else 1e3
        raise ValueError(objective)

    res = differential_evolution(f, bounds, seed=seed, maxiter=maxiter,
                                 popsize=popsize, tol=1e-7, polish=True)
    best = case.evaluate(build(arch, res.x, lib))
    best["x"] = res.x
    return best

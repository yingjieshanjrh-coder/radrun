"""Largest absorption floor at which each optimised geometry (alpha_f = 1e-3
design) still tolerates the 10 GW/m^2 beam cap; writes out/floor_spec.json."""

import json
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from radrun.design import ARCHITECTURES, build  # noqa: E402
from radrun.materials import library  # noqa: E402
from radrun.sail import SailCase  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
CAP = 10e9


def main():
    rows = json.loads((ROOT / "out" / "designs.json").read_text())
    case = SailCase(n_band=12, p_beam=None)
    out = []
    for arch in ARCHITECTURES:
        x = next(r["x"] for r in rows if r["arch"] == arch and r["a_floor"] == 1e-3)

        def f(log_a):
            r = case.evaluate(build(arch, x, library(a_floor=10 ** log_a)))
            return np.log(r["I_c"] / CAP)

        lo, hi = -7.0, -1.0
        a_max = 10 ** brentq(f, lo, hi, xtol=1e-3) if f(lo) > 0 > f(hi) else (
            np.inf if f(hi) > 0 else 0.0)
        out.append(dict(arch=arch, x=x, a_max=a_max))
        print(arch, [round(1e3 * v) for v in x], f"alpha_f,max = {a_max:.3g} cm^-1", flush=True)
    (ROOT / "out" / "floor_spec.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()

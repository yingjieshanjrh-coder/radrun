"""Optimise every architecture across absorption floors; writes out/designs.json."""

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from radrun.design import ARCHITECTURES, optimise  # noqa: E402
from radrun.materials import library  # noqa: E402
from radrun.sail import SailCase  # noqa: E402

FLOORS = (1e-4, 1e-3, 1e-2, 1e-1)
OUT = Path(__file__).resolve().parents[1] / "out" / "designs.json"


def main():
    rows = []
    for a0 in FLOORS:
        lib = library(a_floor=a0)
        for arch in ARCHITECTURES:
            case = SailCase(n_band=12, p_beam=100e9)
            r = optimise(arch, case=case, lib=lib)
            rows.append(dict(arch=arch, a_floor=a0, x=list(map(float, r["x"])),
                             D=r["D"], I_c=r["I_c"], T_c=r["T_c"], I_op=r["I_op"],
                             sigma=r["sigma"], R_mean=r["R_mean"]))
            print(a0, arch, f"D={r['D'] / 1e9:.3g} Gm", f"Ic={r['I_c'] / 1e9:.3g}",
                  f"Tc={r['T_c']:.0f}", [round(1e3 * v) for v in r["x"]], flush=True)
            OUT.write_text(json.dumps(rows, indent=1))


if __name__ == "__main__":
    main()

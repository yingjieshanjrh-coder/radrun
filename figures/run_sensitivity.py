"""Re-optimise all architectures for several dielectric T* at alpha_f = 1e-2 cm^-1;
writes out/sensitivity.json."""

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from radrun.design import ARCHITECTURES, optimise  # noqa: E402
from radrun.materials import library  # noqa: E402
from radrun.sail import SailCase  # noqa: E402

T_STARS = (250.0, 400.0, 800.0)
OUT = Path(__file__).resolve().parents[1] / "out" / "sensitivity.json"


def main():
    rows = []
    for ts in T_STARS:
        lib = library(a_floor=1e-2, t_star=ts)
        for arch in ARCHITECTURES:
            r = optimise(arch, case=SailCase(n_band=12, p_beam=100e9), lib=lib)
            rows.append(dict(arch=arch, t_star=ts, x=list(map(float, r["x"])),
                             D=r["D"], I_c=r["I_c"], T_c=r["T_c"], I_op=r["I_op"],
                             sigma=r["sigma"], R_mean=r["R_mean"]))
            print(ts, arch, f"D={r['D'] / 1e9:.3g} Gm", f"Tc={r['T_c']:.0f}", flush=True)
            OUT.write_text(json.dumps(rows, indent=1))


if __name__ == "__main__":
    main()

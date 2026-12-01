"""Fig. S1: optical constants used (laser band and thermal infrared)."""

import numpy as np

from style import plt, save, panel
from radrun import library

lib = library()
fig, axs = plt.subplots(1, 2, figsize=(6.4, 2.5), constrained_layout=True)

lam = np.linspace(1.5, 1.95, 100)
ax = axs[0]
for name, m in lib.items():
    ax.plot(lam, m.n_nir(lam), label=name)
ax.set(xlabel=r"$\lambda$ ($\mu$m)", ylabel="n (laser band)")
ax.legend(frameon=False, fontsize=7, ncol=2, loc="center right")
panel(ax, "a")

lam = np.geomspace(2, 60, 800)
nu = 1e4 / lam
ax = axs[1]
for name, m in lib.items():
    eo, ee = m.eps_ir_tensor(nu)
    ax.semilogy(lam, np.maximum(eo.imag, 1e-4), label=name)
    if m.uniaxial:
        ax.semilogy(lam, np.maximum(ee.imag, 1e-4), color=ax.lines[-1].get_color(), ls=":")
ax.set(xlabel=r"$\lambda$ ($\mu$m)", ylabel=r"Im $\epsilon$ (thermal IR)", ylim=(1e-3, 1e3))
ax.set_xscale("log")
ax.set_xticks([2, 5, 10, 20, 50], ["2", "5", "10", "20", "50"])
ax.minorticks_off()
panel(ax, "b")
save(fig, "figS1_optical_constants")

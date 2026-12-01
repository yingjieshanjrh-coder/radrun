"""Fig. 1: radiative balance and the share-weighted runaway criterion."""

import numpy as np

from style import plt, save, panel
from radrun import library, Stack

lib = library(a_floor=1e-2)
cases = {
    "Si/SiO2": [(lib["Si"], 0.093), (lib["SiO2"], 0.097)],
    "hBN/SiN/Si/SiN": [(lib["hBN"], 0.004), (lib["SiN"], 0.019),
                       (lib["Si"], 0.080), (lib["SiN"], 0.073)],
}

fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.4), constrained_layout=True)

st = Stack(cases["Si/SiO2"])
ic, tc = st.critical(tpa=False)
A = st.absorptance()
ax = axs[0]
ax.loglog(st.T, st.p_rad, "k", label=r"$P_{\rm rad}$")
for f, ls in zip((0.3, 1.0, 3.0), (":", "-", "--")):
    ax.loglog(st.T, f * ic * A, ls, color="C3",
              label=fr"$I A$, $I={f:g}\,I_c$")
ax.plot(tc, np.interp(tc, st.T, st.p_rad), "o", mfc="w", color="C3")
ax.set_xticks([200, 300, 500, 1000])
ax.set_xticklabels(["200", "300", "500", "1000"])
ax.minorticks_off()
ax.set(xlim=(200, 1500), ylim=(1e1, 1e6), xlabel="T (K)", ylabel=r"Power (W m$^{-2}$)")
ax.legend(frameon=False, loc="upper left")
panel(ax, "a")

ax = axs[1]
for (name, layers), c in zip(cases.items(), ("C2", "C5")):
    s = Stack(layers)
    chi, shares, _ = s.chi_absorption()
    thr = 4 + s.chi_emission()
    ax.plot(s.T, chi, color=c, label=fr"$\chi_A$ {name}")
    ax.plot(s.T, thr, color=c, ls="--", lw=1)
    _, t_c = s.critical(tpa=False)
    ax.axvline(t_c, color=c, lw=0.6, ls=":")
ax.plot([], [], "k--", lw=1, label=r"$4+\chi_\varepsilon$")
ax.set(xlim=(250, 900), ylim=(0, 12), xlabel="T (K)", ylabel="log-derivative")
ax.legend(frameon=False, loc="upper left")
panel(ax, "b")

ax = axs[2]
for (name, layers), c in zip(cases.items(), ("C2", "C5")):
    s = Stack(layers)
    k_si = [m.name for m in s.mats].index("Si")
    si = s.mats[k_si]
    act = si.a_act * np.exp(-si.theta / s.T) * s.d[k_si] * 1e-4 * s.g1[0, k_si]
    ax.semilogy(s.T, act / s.absorptance(), color=c, label=name)
    _, t_c = s.critical(tpa=False)
    m = 4 + np.interp(t_c, s.T, s.chi_emission())
    ax.plot(t_c, m * t_c / lib["Si"].theta, "o", color=c, mfc="w")
ax.set(xlim=(250, 900), ylim=(1e-3, 1.2), xlabel="T (K)", ylabel="activated Si share $s_a$")
ax.plot([], [], "ko", mfc="w", label=r"$s_a=(4+\chi_\varepsilon)T_c/\Theta$")
ax.legend(frameon=False, loc="lower right")
panel(ax, "c")

save(fig, "fig1_criterion")
print(f"Si/SiO2: I_c={ic / 1e9:.3g} GW/m2, T_c={tc:.0f} K")

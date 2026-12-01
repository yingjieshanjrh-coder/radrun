"""Fig. 5: the criterion outside laser sails."""

import numpy as np

from style import plt, save, panel
from radrun import library, Stack
from radrun import applications as app

lib = library(a_floor=1e-2)
T = np.linspace(250, 1500, 400)

fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.5), constrained_layout=True)

ax = axs[0]
ax.fill_between(T, 2.0, 4.0, color="0.85", lw=0, label=r"$4+\chi_\varepsilon$ (thin film to bulk)")
ax.plot(T, app.chi_metal(T), "k", label="metal (Hagen-Rubens)")
for ts, ls in zip((200, 400, 800), (":", "--", "-.")):
    ax.plot(T, T / ts, color="C0", ls=ls, label=fr"dielectric, $T^*$={ts} K")
st = Stack([(lib["Si"], 0.093), (lib["SiO2"], 0.097)])
chi, _, _ = st.chi_absorption()
ax.plot(st.T, chi, color="C2", label="Si/SiO2 stack")
ax.set(xlim=(250, 1500), ylim=(0, 17), xlabel="T (K)", ylabel=r"$\chi_A$")
ax.legend(frameon=False, fontsize=6, loc="upper right")
panel(ax, "a")

ax = axs[1]
pairs = np.arange(1, 9)
for hi, c in (("TiO2", "C1"), ("Si", "C2")):
    res = [app.relay_mirror_limit(lib, hi, "SiO2", n, lam0=1.55) for n in pairs]
    ic = np.array([r["I_c"] for r in res]) / 1e9
    ax.semilogy(pairs, ic, "o-", color=c, ms=3, label=f"{hi}/SiO2")
    print(hi, "R:", [round(r["R"], 4) for r in res])
ax.set(xlabel="quarter-wave pairs", ylabel=r"$I_c$ (GW m$^{-2}$)")
ax.set_yticks([1.5, 2, 3, 4, 6], ["1.5", "2", "3", "4", "6"])
ax.minorticks_off()
ax.legend(frameon=False, fontsize=7)
panel(ax, "b")

ax = axs[2]
eb = np.linspace(0.05, 0.95, 50)
for tmax, ls in ((600.0, "-"), (900.0, "--")):
    r = app.solar_sail_perihelion(tmax, 0.09, 0.03, eb)
    ax.plot(eb, r * 215.03, color="k", ls=ls, label=f"$T_{{max}}$ = {tmax:.0f} K")
ax.set(xlabel="back-side emissivity", ylabel=r"perihelion ($R_\odot$)")
ax.legend(frameon=False, fontsize=7)
panel(ax, "c")

save(fig, "fig5_applications")

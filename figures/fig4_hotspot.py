"""Fig. 4: dust hotspots, minimum sheet conductance and spreader cost."""

import numpy as np

from style import plt, save, panel
from radrun import library, Stack
from radrun import hotspot as hs
from scipy.special import k0

lib = library(a_floor=1e-2)
layers = [(lib["hBN"], 0.008), (lib["TiO2"], 0.091), (lib["SiN"], 0.073)]
st = Stack(layers)
ic, tc = st.critical()
I = 0.5 * ic
A = st.absorptance()
bg = hs.Background(st.T, A, st.p_rad, heat_cap=0.7 * st.areal_density)
t0, tu = bg.roots(I)
K = bg.stiffness(t0, I)
G0 = sum(m.kappa * d * 1e-6 for m, d in st.layers)
print(f"I={I / 1e9:.2f} GW/m2 T0={t0:.0f} Tu={tu:.0f} K={K:.2f} G0={G0:.2e} W/K")

fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.5), constrained_layout=True)

ax = axs[0]
a = 1e-6
for G, c in zip((3e-6, 1e-5, 3e-5), ("C3", "C1", "C0")):
    r, T, ok = hs.simulate(bg, I, G, a, n=260)
    L = np.sqrt(G / K)

    rr = np.geomspace(a, 20 * L, 200)
    lin = I * a ** 2 / (2 * G) * k0(rr / L)  # P/(2 pi G) K0(r/L), P = I pi a^2
    ax.loglog(1e6 * r, np.maximum(T - t0, 1e-2), color=c,
              label=f"G={G:.0e} W/K" + ("" if ok else " (runaway)"))
    ax.loglog(1e6 * rr, lin, color=c, ls=":", lw=1)
ax.axhline(tu - t0, color="k", lw=0.6, ls="--")
ax.text(0.12, (tu - t0) * 1.15, r"$T_u-T_0$", fontsize=7)
ax.set(xlabel=r"r ($\mu$m)", ylabel=r"$T-T_0$ (K)", ylim=(1, 3e3), xlim=(0.1, 3e4))
ax.legend(frameon=False, fontsize=6.5, loc="lower left")
panel(ax, "a")

ax = axs[1]
radii = np.array([0.3, 0.6, 1.0, 2.0, 4.0]) * 1e-6
g_num = [hs.g_critical(bg, I, ai, g_lo=1e-8, g_hi=1e-2, iters=14) for ai in radii]
g_est = [hs.g_min_estimate(I, ai, K, tu - t0) for ai in radii]
ax.loglog(1e6 * radii, g_num, "ko", mfc="w", label="transient simulation")
ax.loglog(1e6 * radii, g_est, "C3-", label="closed-form estimate")
ax.axhline(G0, color="C0", ls="--", lw=1, label="bare stack")
ax.set(xlabel=r"dust radius a ($\mu$m)", ylabel=r"$G_{\min}$ (W/K)")
ax.set_xticks([0.3, 1, 4], ["0.3", "1", "4"])
ax.minorticks_off()
ax.legend(frameon=False, fontsize=6.5)
panel(ax, "b")

ax = axs[2]
g_need = g_num[2]
names, dmass, dabs = [], [], []
gam = st.g1[0].mean()
for name, p in hs.SPREADERS.items():
    t = g_need / p["kappa"]  # m
    if "layer" in p:
        nl = np.ceil(t / (p["layer"] * 1e-6))
        t = nl * p["layer"] * 1e-6
        da = nl * p["a_layer"]
    else:
        da = p["alpha"] * t * 1e2 * gam
    names.append(name)
    dmass.append(p["rho"] * t * 1e6 / st.areal_density)
    dabs.append(da / A[np.searchsorted(st.T, 300)])
x = np.arange(len(names))
ax.bar(x - 0.2, dmass, 0.4, label=r"$\Delta\sigma/\sigma$", color="C0")
ax.bar(x + 0.2, dabs, 0.4, label=r"$\Delta A/A$", color="C3")
ax.set_yscale("log")
ax.set_xticks(x, names, rotation=30, fontsize=7.5)
ax.set(ylabel=r"penalty for $a=1\,\mu$m", ylim=(1e-3, 1e8))
ax.legend(frameon=False, fontsize=6.5, loc="upper left")
panel(ax, "c")

save(fig, "fig4_hotspot")
print("G_num", np.array(g_num), "G_est", np.array(g_est))
print(dict(zip(names, zip(np.round(dmass, 4), np.array(dabs)))))

"""Fig. 2: logarithmic law for the runaway temperature of a stack with one
thermally activated absorber."""

import numpy as np

from style import plt, save, panel
from radrun import library, Stack, thermal

lib = library(a_floor=1e-2)
theta = lib["Si"].theta
ratios = np.geomspace(3e3, 1e10, 60)

fig, axs = plt.subplots(1, 2, figsize=(6.4, 2.6), constrained_layout=True)

# closed form against direct maximisation, constant emissivity
T = np.geomspace(150, 3000, 5000)
eps = 0.3
p = thermal.SIGMA * eps * T ** 4
tc_num, ic_num = [], []
for r in ratios:
    i, t = thermal.runaway_point(T, p, 1e-7 * (1 + r * np.exp(-theta / T)))
    tc_num.append(t)
    ic_num.append(i)
tc_ex = [thermal.tc_arrhenius(r, theta) for r in ratios]
tc_ap = [thermal.tc_arrhenius_approx(r, theta) for r in ratios]
tc_0 = theta / np.log(ratios)

# real stacks: Si thickness and position scan inside SiN
pts = []
FLOORS = (1e-4, 1e-2, 1e-1)
for a0 in FLOORS:
    lb = library(a_floor=a0)
    for d_si in (0.02, 0.05, 0.08, 0.12):
        for f in np.linspace(0.0, 1.0, 7):
            clad = 0.3
            layers = [(lb["SiN"], f * clad), (lb["Si"], d_si), (lb["SiN"], (1 - f) * clad)]
            st = Stack(layers)
            k = [m.name for m in st.mats].index("Si")
            a_act = lib["Si"].a_act * st.d[k] * 1e-4 * st.g1[0, k]
            a_f = sum(m.a_floor * d * 1e-4 * g for m, d, g in zip(st.mats, st.d, st.g1[0]))
            ic, tc = st.critical(tpa=False)
            chi_e = np.interp(tc, st.T, st.chi_emission())
            pts.append((a_act / a_f, tc, chi_e, a0, 1e3 * d_si))
pts = np.array(pts)

ax = axs[0]
ax.semilogx(ratios, tc_num, "k", lw=3, alpha=0.25, label="direct maximisation")
ax.semilogx(ratios, tc_ex, "k", label="closed form")
ax.semilogx(ratios, tc_ap, "C3--", label="logarithmic law")
ax.semilogx(ratios, tc_0, "C0:", label=r"$\Theta/\ln(A_a/A_f)$")
ax.set(xlabel=r"$A_a/A_f$", ylabel=r"$T_c$ (K)", ylim=(250, 900))
ax.legend(frameon=False)
panel(ax, "a")

ax = axs[1]
m_mean = 4 + pts[:, 2].mean()
th = [thermal.tc_arrhenius(r, theta, m_mean - 4) for r in ratios]
ax.semilogx(ratios, th, "k", label=fr"closed form, $m={m_mean:.2f}$")
for a0, mk in zip(FLOORS, "o^s"):
    sel = pts[:, 3] == a0
    sc = ax.scatter(pts[sel, 0], pts[sel, 1], c=pts[sel, 4], s=14, marker=mk,
                    cmap="viridis", vmin=20, vmax=120, zorder=3,
                    label=fr"$\alpha_f={a0:g}$ cm$^{{-1}}$")
cb = fig.colorbar(sc, ax=ax, pad=0.01)
cb.set_label("Si thickness (nm)")
ax.set(xlabel=r"$A_a/A_f$ (from $\Gamma_i$)", ylabel=r"$T_c$ of full stack (K)",
       ylim=(250, 800), xlim=(1e3, 1e10))
ax.legend(frameon=False)
panel(ax, "b")
save(fig, "fig2_log_law")
err = np.abs(np.array(tc_num) - np.array(tc_ex)) / np.array(tc_ex)
print("max rel. error Eq.6 vs direct:", err.max())
print("stack T_c range", pts[:, 1].min(), pts[:, 1].max())

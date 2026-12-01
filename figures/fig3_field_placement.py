"""Fig. 3: placing the activated layer in the standing wave."""

import numpy as np

from style import plt, save, panel
from radrun import library, Stack, optics
from radrun.sail import doppler_band

lib = library(a_floor=1e-2)
d_si, clad = 0.06, 0.40
_, lam_band = doppler_band(1.55, 0.2, 10)
fs = np.linspace(0, 1, 41)


def layers(f):
    return [(lib["SiN"], f * clad), (lib["Si"], d_si), (lib["SiN"], (1 - f) * clad)]


rows = []
for f in fs:
    st = Stack(layers(f), lam_band=lam_band)
    k = [m.name for m in st.mats].index("Si")
    ic, tc = st.critical(tpa=True)
    rows.append((st.g1[:, k].max(), st.R.mean(), ic, tc))
rows = np.array(rows)

fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.4), constrained_layout=True)

ax = axs[0]
for f, c in ((fs[np.argmin(rows[:, 0])], "C0"), (fs[np.argmax(rows[:, 0])], "C3")):
    lay = [(m, d) for m, d in layers(f) if d > 0]
    n = [m.n_nir(1.55) for m, _ in lay]
    _, _, zs, es = optics.normal_fields(n, [d for _, d in lay], 1.55)
    for (m, _), z, e in zip(lay, zs, es):
        ax.plot(1e3 * z, e, color=c, lw=2.2 if m.name == "Si" else 1.0)
    ax.plot([], [], color=c, label=f"offset {1e3 * f * clad:.0f} nm")
ax.set(xlabel="depth (nm)", ylabel=r"$|E/E_0|^2$ at 1.55 $\mu$m", ylim=(0, 1.3))
ax.legend(frameon=False, loc="upper right", fontsize=6.5)
panel(ax, "a")

ax = axs[1]
ax.plot(1e3 * fs * clad, rows[:, 0], "k", label=r"$\max_\lambda\Gamma_{\rm Si}$")
ax.set(xlabel="Si offset from lit face (nm)", ylabel=r"$\Gamma_{\rm Si}$")
ax2 = ax.twinx()
ax2.plot(1e3 * fs * clad, rows[:, 1], "C2--")
ax2.set_ylabel(r"band-mean $R$", color="C2")
ax2.tick_params(axis="y", colors="C2", direction="in")
panel(ax, "b")

ax = axs[2]
ax.plot(1e3 * fs * clad, rows[:, 3], "k")
ax.set(xlabel="Si offset from lit face (nm)", ylabel=r"$T_c$ (K)")
ax2 = ax.twinx()
ax2.plot(1e3 * fs * clad, rows[:, 2] / 1e9, "C3--")
ax2.set_ylabel(r"$I_c$ (GW m$^{-2}$)", color="C3")
ax2.tick_params(axis="y", colors="C3", direction="in")
panel(ax, "c")

save(fig, "fig3_field_placement")
g = rows[:, 0]
print(f"Gamma_Si range {g.min():.2f}-{g.max():.2f}; T_c {rows[:, 3].min():.0f}-{rows[:, 3].max():.0f} K; "
      f"I_c {rows[:, 2].min() / 1e9:.2f}-{rows[:, 2].max() / 1e9:.2f} GW/m2")

"""Fig. 6: optimised architectures across absorption floors (reads out/designs.json)."""

import json

import numpy as np

from style import plt, save, panel, COLORS, ROOT
from radrun.design import ARCHITECTURES

rows = json.loads((ROOT / "out" / "designs.json").read_text())
cap = 100e9 / 10.0

fig, axs = plt.subplots(1, 2, figsize=(6.6, 2.7), constrained_layout=True,
                        gridspec_kw=dict(width_ratios=(1.15, 1)))

ax = axs[0]
for arch in ARCHITECTURES:
    r = sorted([x for x in rows if x["arch"] == arch], key=lambda x: x["a_floor"])
    a0 = np.array([x["a_floor"] for x in r])
    D = np.array([x["D"] for x in r]) / 1e9
    limited = np.array([x["I_op"] < 0.999 * cap for x in r])
    ax.loglog(a0, D, color=COLORS[arch], label=arch)
    ax.plot(a0[~limited], D[~limited], "o", color=COLORS[arch], ms=4)
    ax.plot(a0[limited], D[limited], "o", color=COLORS[arch], mfc="w", ms=4)
ax.plot([], [], "ko", ms=4, label="beam-power limited")
ax.plot([], [], "ko", mfc="w", ms=4, label="runaway limited")
ax.set(xlabel=r"absorption floor $\alpha_f$ (cm$^{-1}$)",
       ylabel=r"$D$ to 0.2$c$ (Gm)")
ax.legend(frameon=False, fontsize=6, ncol=1, loc="upper left")
panel(ax, "a")

ax = axs[1]
floors = sorted({x["a_floor"] for x in rows})
best = []
for a0 in floors:
    sub = [x for x in rows if x["a_floor"] == a0]
    single = min((x for x in sub if "/" not in x["arch"]), key=lambda x: x["D"])
    hybrid = min((x for x in sub if "/" in x["arch"]), key=lambda x: x["D"])
    best.append((single["D"] / hybrid["D"], single["arch"], hybrid["arch"]))
ratio = [b[0] for b in best]
ax.semilogx(floors, ratio, "ko-", ms=4)
hy = sorted({b[2] for b in best})
ax.text(0.04, 0.93, "best stack: " + ", ".join(hy), transform=ax.transAxes, fontsize=6.5)
ax.axhline(1, color="0.5", lw=0.6)
ax.set(xlabel=r"absorption floor $\alpha_f$ (cm$^{-1}$)",
       ylabel=r"$D_{\rm best\ single}/D_{\rm best\ stack}$",
       ylim=(0.8, max(ratio) * 1.25), xlim=(5e-5, 0.3))
panel(ax, "b")

save(fig, "fig6_regimes")
for a0, b in zip(floors, best):
    print(a0, b)

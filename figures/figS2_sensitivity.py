"""Fig. S2: optimised acceleration distance vs dielectric thermal sensitivity T*
(reads out/sensitivity.json)."""

import json

import numpy as np

from style import plt, save, panel, COLORS, ROOT
from radrun.design import ARCHITECTURES

rows = json.loads((ROOT / "out" / "sensitivity.json").read_text())
t_stars = sorted({x["t_star"] for x in rows})
archs = list(ARCHITECTURES)

fig, axs = plt.subplots(1, 2, figsize=(6.6, 2.6), constrained_layout=True,
                        gridspec_kw=dict(width_ratios=(1.5, 1)))
ax = axs[0]
w = 0.09
for j, arch in enumerate(archs):
    D = [next(x["D"] for x in rows if x["arch"] == arch and x["t_star"] == t) / 1e9
         for t in t_stars]
    ax.bar(np.arange(len(t_stars)) + (j - (len(archs) - 1) / 2) * w, D, w, color=COLORS[arch], label=arch)
ax.set_yscale("log")
ax.set_ylim(40, 2500)
ax.set_xticks(range(len(t_stars)), [f"{t:.0f}" for t in t_stars])
ax.set(xlabel=r"$T^*$ of wide-gap films (K)", ylabel=r"$D$ to 0.2$c$ (Gm)")
ax.legend(frameon=False, fontsize=5.5, ncol=3, loc="upper right")
panel(ax, "a")

ax = axs[1]
tc = [next(x["T_c"] for x in rows if x["arch"] == "SiN" and x["t_star"] == t) for t in t_stars]
ax.plot(t_stars, np.array(tc) / np.array(t_stars), "ko-", ms=4)
ax.axhline(4, color="0.6", lw=0.6, ls="--")
ax.text(260, 3.75, r"$4$ (constant $\varepsilon$)", fontsize=7, color="0.4")
ax.set(xlabel=r"$T^*$ (K)", ylabel=r"$T_c/T^*$ of SiN sail", ylim=(1, 4.3))
panel(ax, "b")
save(fig, "figS2_sensitivity")
for t in t_stars:
    sub = [x for x in rows if x["t_star"] == t]
    best = min(sub, key=lambda x: x["D"])
    single = min((x for x in sub if "/" not in x["arch"]), key=lambda x: x["D"])
    print(t, best["arch"], round(best["D"] / 1e9, 1), single["arch"], round(single["D"] / 1e9, 1),
          round(single["D"] / best["D"], 2))

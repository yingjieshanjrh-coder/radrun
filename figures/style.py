import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
OUTDIR = ROOT / "figures" / "output"
OUTDIR.mkdir(exist_ok=True)

COLORS = {
    "SiN": "#4C72B0", "TiO2": "#DD8452", "Si/SiO2": "#55A868",
    "TiO2/SiO2": "#C44E52", "Si/SiN": "#64B5CD", "SiN/Si/SiN": "#DA8BC3",
    "TiO2/SiN": "#8C8C8C", "hBN/TiO2/SiN": "#8172B3", "hBN/SiN/Si/SiN": "#937860",
}

plt.rcParams.update({
    "font.size": 9, "axes.labelsize": 9, "legend.fontsize": 7.5,
    "xtick.direction": "in", "ytick.direction": "in",
    "xtick.top": True, "ytick.right": True,
    "axes.linewidth": 0.8, "lines.linewidth": 1.4,
    "figure.dpi": 150, "savefig.dpi": 300, "savefig.bbox": "tight",
    "font.family": "DejaVu Sans", "mathtext.fontset": "dejavusans",
})


def save(fig, name):
    for ext in ("png", "pdf"):
        fig.savefig(OUTDIR / f"{name}.{ext}")
    plt.close(fig)


def panel(ax, label):
    ax.text(-0.16, 1.04, label, transform=ax.transAxes, fontweight="bold", fontsize=10)

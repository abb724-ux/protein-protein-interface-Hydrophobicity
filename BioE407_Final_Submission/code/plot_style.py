"""Shared matplotlib settings and colours (fixed categorical order)."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

INK, MUTED, GRID = "#1f1f1e", "#6b6a64", "#e4e3de"
BLUE, ORANGE, AQUA, YELLOW = "#2a78d6", "#eb6834", "#1baf7a", "#eda100"
REGION_COLOR = {"interior": BLUE, "interface": ORANGE, "exterior": AQUA, "unclassified": YELLOW}
REGION_MARKER = {"interior": "o", "interface": "s", "exterior": "^"}
DPI = 200

plt.rcParams.update(
    {
        "font.size": 10,
        "axes.edgecolor": MUTED,
        "axes.labelcolor": INK,
        "xtick.color": MUTED,
        "ytick.color": MUTED,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "savefig.dpi": DPI,
    }
)


def grid(ax):
    ax.yaxis.grid(True, color=GRID, lw=0.8)
    ax.set_axisbelow(True)


def save(fig, path, tight=False):
    fig.savefig(path, bbox_inches="tight" if tight else None)
    plt.close(fig)

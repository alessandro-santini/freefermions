"""
Plot style of the documentation: the colours of alessandrosantini.dev.

`PAPER`, `INK`, `GREY` and `RULE` are the background, the text, the tick labels
and the grid lines. `olive` is a sequential colormap from the background to a
dark olive. `use_style` applies them to matplotlib.

This module needs matplotlib, which the `plot` extra installs.
"""

import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

PAPER = "#FBFBF9"
INK = "#1B1B1B"
GREY = "#6B6B66"
RULE = "#E2E1DB"

olive = LinearSegmentedColormap.from_list(
    "olive", [PAPER, "#DDE3B0", "#B8C46A", "#7A8B00", "#4C5700", "#1F2400"]
)


def use_style() -> None:
    """Set the matplotlib defaults (`plt.rcParams`) to the colours of this module."""
    plt.rcParams.update(
        {
            "figure.facecolor": PAPER,
            "axes.facecolor": PAPER,
            "savefig.facecolor": PAPER,
            "text.color": INK,
            "axes.labelcolor": INK,
            "axes.edgecolor": RULE,
            "xtick.color": GREY,
            "ytick.color": GREY,
            "font.size": 11,
            "axes.spines.top": False,
            "axes.spines.right": False,
        }
    )

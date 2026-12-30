"""Light and dark theme of the figures of the guide."""

from pathlib import Path

import matplotlib.pyplot as plt

from freefermions.visualization import COLORS

FOLDER = Path(__file__).parents[2] / "docs" / "images" / "guide"

# The same hues, lighter for a dark background
DARK = {
    "olive": "#B8C46A",
    "purple": "#A6ACDF",
    "teal": "#7FBCD2",
    "rust": "#E8997A",
    "gray": "#A9A9A4",
}


def themes():
    """Name, color of the text and of the lines, and colors of the data, with the style set."""
    for theme, ink, colors in (("light", "black", COLORS), ("dark", "#E0E0E0", DARK)):
        names = ("text.color", "axes.labelcolor", "axes.edgecolor", "xtick.color", "ytick.color")
        style = dict.fromkeys(names, ink) | {"svg.hashsalt": "guide", "font.size": 12}
        with plt.rc_context(style | {"figure.figsize": (6.4, 3.8), "figure.autolayout": True}):
            yield theme, ink, colors


def save(name, theme):
    plt.savefig(FOLDER / f"{name}-{theme}.svg", transparent=True, metadata={"Date": None})
    plt.close()

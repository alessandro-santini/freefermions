"""Figures of the pages of the guide on the solvers, made by the code of the pages themselves."""

import re
from pathlib import Path

import matplotlib.pyplot as plt

from freefermions.visualization import COLORS

DOCS = Path(__file__).parents[2] / "docs"


def make_figures(page, theme, ink, olive):
    """Run the examples of a page, and save its figures where it calls plt.show()."""
    text = (DOCS / "guide" / f"{page}.md").read_text(encoding="utf-8")
    code = "".join(re.findall(r"^```python\n(.*?)^```", text, re.M | re.S))
    code = code.replace('"black"', f'"{ink}"').replace('"olive"', f'"{olive}"')
    names = {}
    for number, part in enumerate(code.split("plt.show()\n")[:-1], start=1):
        exec(part, names)
        path = DOCS / "images" / "guide" / f"{page}-{number}-{theme}.svg"
        plt.savefig(path, transparent=True, metadata={"Date": None})
        plt.close()


for theme, ink, olive in (("light", "black", COLORS["olive"]), ("dark", "#E0E0E0", "#B8C46A")):
    style = dict.fromkeys(["text.color", "axes.labelcolor", "axes.edgecolor"], ink)
    style |= {"xtick.color": ink, "ytick.color": ink, "font.size": 12, "svg.hashsalt": "guide"}
    with plt.rc_context(style | {"figure.figsize": (6.4, 3.8), "figure.autolayout": True}):
        for page in ("open-systems", "ssesolve"):
            make_figures(page, theme, ink, olive)

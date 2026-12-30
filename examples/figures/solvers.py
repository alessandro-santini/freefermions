"""Figures of the pages of the guide that show the code of their plots, made by that code."""

import re
from pathlib import Path

import matplotlib.pyplot as plt
from style import SQUARE, WIDE, save, themes

from freefermions import visualization

PAGES = (
    "distance",
    "dynamics",
    "floquet",
    "magic",
    "mcsolve",
    "measurements",
    "mesolve",
    "open-systems",
    "ssesolve",
)
SQUARES = (  # no time axis
    "distance-1",
    "distance-2",
    "floquet-2",
    "magic-1",
    "measurements-1",
    "measurements-2",
    "mesolve-2",
    "open-systems-1",
)
GUIDE = Path(__file__).parents[2] / "docs" / "guide"

for theme, ink, colors in themes():
    visualization.COLORS = colors  # the pages import it from there
    for page in PAGES:
        text = (GUIDE / f"{page}.md").read_text(encoding="utf-8")
        code = "".join(re.findall(r"^```python\n(.*?)^```", text, re.M | re.S))
        names = {}
        for number, part in enumerate(code.replace('"black"', f'"{ink}"').split("plt.show()\n")):
            name = f"{page}-{number + 1}"
            plt.rcParams["figure.figsize"] = SQUARE if name in SQUARES else WIDE
            exec(part, names)
            if "plt." in part:
                save(name, theme)

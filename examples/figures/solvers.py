"""Figures of the pages of the guide on the solvers, made by the code of the pages themselves."""

import re
from pathlib import Path

import matplotlib.pyplot as plt
from style import SQUARE, WIDE, save, themes

from freefermions import visualization

SQUARES = ("floquet-2", "measurements-1", "measurements-2", "open-systems-1")  # no time axis
GUIDE = Path(__file__).parents[2] / "docs" / "guide"

for theme, ink, colors in themes():
    visualization.COLORS = colors  # the pages import it from there
    for page in ("dynamics", "floquet", "measurements", "open-systems", "ssesolve"):
        text = (GUIDE / f"{page}.md").read_text(encoding="utf-8")
        code = "".join(re.findall(r"^```python\n(.*?)^```", text, re.M | re.S))
        names = {}
        for number, part in enumerate(code.replace('"black"', f'"{ink}"').split("plt.show()\n")):
            name = f"{page}-{number + 1}"
            plt.rcParams["figure.figsize"] = SQUARE if name in SQUARES else WIDE
            exec(part, names)
            if "plt." in part:
                save(name, theme)

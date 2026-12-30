"""Figures of the pages of the guide on the solvers, made by the code of the pages themselves."""

import re
from pathlib import Path

from style import save, themes

from freefermions import visualization

GUIDE = Path(__file__).parents[2] / "docs" / "guide"

for theme, ink, colors in themes():
    visualization.COLORS = colors  # the pages import it from there
    for page in ("open-systems", "ssesolve"):
        text = (GUIDE / f"{page}.md").read_text(encoding="utf-8")
        code = "".join(re.findall(r"^```python\n(.*?)^```", text, re.M | re.S))
        names = {}
        for number, part in enumerate(code.replace('"black"', f'"{ink}"').split("plt.show()\n")):
            exec(part, names)
            if "plt." in part:
                save(f"{page}-{number + 1}", theme)

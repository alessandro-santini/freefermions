"""The Python examples of the guide run, in order, and give the values written in their comments."""

import re
from pathlib import Path

import matplotlib.pyplot as plt
import pytest

GUIDE = Path(__file__).parents[1] / "docs" / "guide"
PAGES = sorted(page for page in GUIDE.glob("*.md") if page.stem not in ("index", "conventions"))


@pytest.mark.parametrize("page", PAGES, ids=lambda page: page.stem)
def test_examples(page, monkeypatch):
    monkeypatch.setattr(plt, "show", plt.close)  # no window
    text = page.read_text(encoding="utf-8")
    if "plt.show()" in text:  # the long examples, with fewer trajectories
        text = re.sub(r"ntraj=\d+", "ntraj=2", text)
    blocks = re.findall(r"^```python\n(.*?)^```", text, re.M | re.S)
    assert blocks
    names = {}
    for block in blocks:
        exec(block, names)
        for expression, value in re.findall(r"^(\S.*?)  # (-?\d+\.\d+)$", block, re.M):
            digits = len(value.split(".")[1])
            assert round(float(eval(expression, names)), digits) == float(value), expression

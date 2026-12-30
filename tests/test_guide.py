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
    blocks = re.findall(r"^```python\n(.*?)^```", page.read_text(encoding="utf-8"), re.M | re.S)
    assert blocks
    names = {}
    for block in blocks:
        if "plt.show()" in block:  # the long examples, with fewer trajectories
            block = re.sub(r"ntraj=\d+", "ntraj=2", block)
        exec(block, names)
        for expression, value in re.findall(r"^(\S.*?)  # (-?\d+\.\d+)$", block, re.M):
            digits = len(value.split(".")[1])
            assert round(float(eval(expression, names)), digits) == float(value), expression

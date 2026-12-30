"""The Python examples of the guide run, in order, and give the values written in their comments."""

import re
from pathlib import Path

import pytest

PAGES = sorted((Path(__file__).parents[1] / "docs" / "guide").glob("*.md"))


@pytest.mark.parametrize("page", PAGES, ids=lambda page: page.stem)
def test_examples(page):
    blocks = re.findall(r"^```python\n(.*?)^```", page.read_text(encoding="utf-8"), re.M | re.S)
    assert blocks
    names = {}
    for block in blocks:
        exec(block, names)
        for expression, value in re.findall(r"^(\S.*?)  # (-?\d+\.\d+)$", block, re.M):
            digits = len(value.split(".")[1])
            assert round(float(eval(expression, names)), digits) == float(value), expression

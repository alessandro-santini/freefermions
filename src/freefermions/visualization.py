"""
Colors for plots.

`COLORS` maps the name of a color to its hex value: `olive` is for data,
`purple`, `rust`, `teal` and `darkolive` for further curves, `ink` and `gray`
for notes. Fits and reference lines are black in the examples. Some of these
colors look the same in gray scale or to color-blind readers: give the curves
of one plot also different lines or markers. `olive` is a sequential colormap
from white to a dark olive, for heat maps.
"""

from collections.abc import Mapping

from matplotlib.colors import LinearSegmentedColormap

__all__ = ["COLORS", "olive"]

COLORS: Mapping[str, str] = {
    "olive": "#7A8B00",
    "purple": "#5B63A6",
    "rust": "#C0643F",
    "teal": "#4A7484",
    "darkolive": "#4A5400",
    "ink": "#1B1B1B",
    "gray": "#6B6B66",
}

olive = LinearSegmentedColormap.from_list(
    "olive", ["#FFFFFF", "#DDE3B0", "#B8C46A", "#7A8B00", "#4C5700", "#1F2400"]
)

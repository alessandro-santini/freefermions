import subprocess
import sys

from matplotlib.colors import is_color_like, to_hex

from freefermions.visualization import COLORS, olive


def test_the_colors_are_valid_and_the_colormap_starts_from_white():
    assert all(is_color_like(color) for color in COLORS.values())
    assert to_hex(olive(0.0)).upper() == "#FFFFFF"


def test_the_import_does_not_change_the_defaults_of_matplotlib():
    code = (
        "import matplotlib; before = dict(matplotlib.rcParams); "
        "import freefermions.visualization; assert dict(matplotlib.rcParams) == before"
    )
    subprocess.run([sys.executable, "-c", code], check=True)

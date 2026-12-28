import matplotlib
import matplotlib.pyplot as plt
from matplotlib.colors import to_hex

from freefermions import visualization


def test_use_style_sets_the_colours_and_olive_starts_from_the_background():
    with matplotlib.rc_context():
        visualization.use_style()
        assert plt.rcParams["figure.facecolor"] == visualization.PAPER
        assert plt.rcParams["text.color"] == visualization.INK
    assert to_hex(visualization.olive(0.0)).upper() == visualization.PAPER

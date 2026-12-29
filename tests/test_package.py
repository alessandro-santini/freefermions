from importlib.metadata import version

import pytest

import freefermions
from freefermions import _kernels, correlators


def test_version_comes_from_the_package_metadata():
    assert freefermions.__version__ == version("freefermions")


def test_public_api():
    for name in freefermions.__all__:
        assert hasattr(freefermions, name), name
    assert not hasattr(freefermions, "correlation_functions")  # legacy alias, removed in 0.3.0
    assert not hasattr(freefermions, "version")  # importlib helper must not leak


@pytest.mark.parametrize("name", ["HAVE_NUMBA", "_pfaffian_numpy", "pfaffian"])
def test_kernels_keep_their_old_import_path(name):
    assert getattr(correlators, name) is getattr(_kernels, name)

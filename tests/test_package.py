import builtins
import os
import runpy
import subprocess
import sys
from importlib.metadata import version

import numpy as np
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


@pytest.mark.parametrize("error", [ImportError, OSError])  # missing, or its library does not load
def test_kernels_run_on_numpy_when_numba_does_not_load(monkeypatch, error):
    original_import = builtins.__import__

    def import_without_numba(name, *args, **kwargs):
        if name == "numba":
            raise error(name)
        return original_import(name, *args, **kwargs)

    monkeypatch.setattr(builtins, "__import__", import_without_numba)
    kernels = runpy.run_path(_kernels.__file__)
    assert not kernels["HAVE_NUMBA"]
    assert np.isclose(kernels["pfaffian"](np.array([[0, 2], [-2, 0]])), 2)


def test_import_without_a_writable_cache_folder():
    # The only locator left never finds a folder for the kernels, as in a read-only installation.
    env = {**os.environ, "NUMBA_CACHE_LOCATOR_CLASSES": "IPythonCacheLocator"}
    code = "from freefermions.correlators import HAVE_NUMBA; assert not HAVE_NUMBA"
    subprocess.run([sys.executable, "-c", code], env=env, check=True)

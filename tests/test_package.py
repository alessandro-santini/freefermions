import builtins
import os
import runpy
import subprocess
import sys
from importlib.metadata import version
from importlib.resources import files

import numpy as np
import pytest

import freefermions
from freefermions import _kernels, correlators, thermodynamics


def test_version_comes_from_the_package_metadata():
    assert freefermions.__version__ == version("freefermions")


def test_the_type_checkers_of_the_users_see_the_annotations():
    assert files("freefermions").joinpath("py.typed").is_file()  # PEP 561


def test_public_api():
    for name in freefermions.__all__:
        assert hasattr(freefermions, name), name
    assert {"correlators", "dynamics", "quantum_info"} <= set(freefermions.__all__)
    for name in freefermions._REMOVED:
        assert not hasattr(freefermions, name), name
    assert not hasattr(freefermions, "version")  # importlib helper must not leak


@pytest.mark.parametrize(
    "name, replacement",
    [
        ("CorrelationFunctions", "removed: use GaussianState.ground"),
        ("SuddenQuench", "removed: use GaussianState.evolve"),
        ("RampEvolution", "removed: use dynamics.sesolve"),
        ("XYHamiltonian", r"renamed.* use XYChain\(L, Jx, Jy, h\)"),
        ("LongRangeKitaevHamiltonian", r"renamed.* use LongRangeKitaevChain\(L, J=J, h=h, "),
        ("ground_state_energy_and_parity", "removed: build the chain H with pbc=True"),
        ("parity_sector_hamiltonians", "removed: a chain H with pbc=True holds the two"),
    ],
)
def test_the_error_for_an_old_name_gives_its_replacement(name, replacement):
    message = f"^{name} was {replacement}.*CHANGELOG"
    with pytest.raises(ImportError, match=message):
        exec(f"from freefermions import {name}")
    with pytest.raises(AttributeError, match=message):
        getattr(freefermions, name)


def test_the_error_for_an_old_name_of_the_thermodynamics():
    assert len(thermodynamics._REMOVED) == 5
    for name in thermodynamics._REMOVED:
        new = name.removeprefix("projected_")
        assert callable(getattr(thermodynamics, new)) and not hasattr(thermodynamics, name)
        message = rf"^{name} was removed: use {new}\(H, beta\).*CHANGELOG"
        with pytest.raises(ImportError, match=message):
            exec(f"from freefermions.thermodynamics import {name}")
        with pytest.raises(AttributeError, match=message):
            getattr(thermodynamics, name)


@pytest.mark.parametrize("module", [freefermions, thermodynamics], ids=lambda m: m.__name__)
def test_the_error_for_a_name_that_never_existed(module):
    name = module.__name__
    with pytest.raises(ImportError, match=rf"^cannot import name 'Unknown' from '{name}'"):
        exec(f"from {name} import Unknown")
    with pytest.raises(AttributeError, match=rf"^module '{name}' has no attribute 'Unknown'$"):
        module.Unknown  # noqa: B018


@pytest.mark.parametrize("name", ["HAVE_NUMBA", "pfaffian"])
def test_public_names_of_the_kernels(name):
    assert getattr(correlators, name) is getattr(_kernels, name)


@pytest.mark.parametrize(
    "error, warns",
    [
        (ModuleNotFoundError("No module named 'numba'", name="numba"), False),
        (ImportError("Numba needs NumPy 2.5 or less"), True),
        (OSError("Could not find/load shared object file"), True),
    ],
)
def test_numpy_path_when_numba_does_not_load(monkeypatch, recwarn, error, warns):
    original_import = builtins.__import__

    def import_without_numba(name, *args, **kwargs):
        if name == "numba":
            raise error
        return original_import(name, *args, **kwargs)

    monkeypatch.setattr(builtins, "__import__", import_without_numba)
    kernels = runpy.run_path(_kernels.__file__)
    assert not kernels["HAVE_NUMBA"]
    assert np.isclose(kernels["pfaffian"](np.array([[0, 2], [-2, 0]])), 2)
    assert [str(error) in str(w.message) for w in recwarn] == [True] * warns


def test_numba_without_a_writable_cache_folder():
    # The only locator left never finds a folder for the kernels, as in a read-only installation.
    env = {**os.environ, "NUMBA_CACHE_LOCATOR_CLASSES": "IPythonCacheLocator"}
    code = f"""
from freefermions.correlators import HAVE_NUMBA, pfaffian
assert HAVE_NUMBA == {_kernels.HAVE_NUMBA}
assert abs(pfaffian([[0, 2], [-2, 0]]) - 2) < 1e-12
"""
    subprocess.run([sys.executable, "-c", code], env=env, check=True)

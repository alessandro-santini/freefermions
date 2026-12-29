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


def test_parallel_kernels_from_several_python_threads():
    # In a subprocess: the threads of numba on macOS abort the process if they are entered twice.
    code = """
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from freefermions import CorrelationFunctions, XYHamiltonian

corr = CorrelationFunctions(XYHamiltonian(16, 1.0, 0.3, 0.5, pbc=False))
with ThreadPoolExecutor(4) as pool:
    xx = [pool.submit(corr.xx_correlator_matrix) for _ in range(40)]
    entropy = [pool.submit(corr.entanglement_entropy_profile) for _ in range(40)]
for futures, serial in (
    (xx, corr.xx_correlator_matrix()),
    (entropy, corr.entanglement_entropy_profile()),
):
    for future in futures:
        np.testing.assert_allclose(future.result(), serial, rtol=0, atol=1e-13)
"""
    subprocess.run([sys.executable, "-c", code], check=True)


@pytest.mark.skipif(not hasattr(os, "fork"), reason="needs os.fork")
def test_parallel_kernels_after_a_fork_during_a_computation():
    # Another thread is inside a kernel when the process forks: the child must not wait for it.
    code = """
import os, signal, threading
from freefermions import CorrelationFunctions, XYHamiltonian, _kernels

corr = CorrelationFunctions(XYHamiltonian(8, 1.0, 0.3, 0.5, pbc=False))
corr.xx_correlator_matrix()
inside = threading.Event()

def slow_kernel():
    inside.set()
    threading.Event().wait(0.5)

threading.Thread(target=_kernels._one_thread_at_a_time(slow_kernel)).start()
inside.wait()
pid = os.fork()
if pid == 0:
    signal.alarm(10)  # stops the child if it hangs
    corr.xx_correlator_matrix()
    os._exit(0)
assert os.waitpid(pid, 0)[1] == 0
"""
    subprocess.run([sys.executable, "-c", code], check=True)

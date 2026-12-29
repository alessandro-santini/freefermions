"""
The parallel kernels with threads, signals and forks. Each test runs in a new process, since numba
aborts it when its threads are used in the wrong way, and a wrong lock hangs it.
"""

import os
import signal
import subprocess
import sys

import pytest

from freefermions.correlators import HAVE_NUMBA

SETUP = """
import multiprocessing, os, signal, threading, time
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import numpy.testing
from freefermions import CorrelationFunctions, XYHamiltonian, _kernels

sizes = (16, 64 if _kernels.HAVE_NUMBA else 32)  # large: tens of ms in one kernel
small, large = (CorrelationFunctions(XYHamiltonian(L, 1.0, 0.3, 0.5, pbc=False)) for L in sizes)
kernels = (small.xx_correlator_matrix, small.entanglement_entropy_profile)
expected = [kernel() for kernel in kernels]
expected_large = large.xx_correlator_matrix()

def check(*_):
    for kernel, value in zip(kernels, expected):
        np.testing.assert_allclose(kernel(), value, rtol=0, atol=1e-13)

def check_from_threads(*_):
    with ThreadPoolExecutor(4) as pool:
        results = list(pool.map(lambda n: kernels[n % 2](), range(80)))  # the two alternate
    for n, result in enumerate(results):
        np.testing.assert_allclose(result, expected[n % 2], rtol=0, atol=1e-13)

class LockOfTheParent:
    # The kernels compiled with parallel=True run only inside the lock.
    lock, pid = _kernels._parallel_lock, os.getpid()

    def __enter__(self):
        assert os.getpid() == self.pid, "parallel kernel in a forked process"
        self.lock.acquire()

    def __exit__(self, *_):
        self.lock.release()
"""

needs_fork = pytest.mark.skipif(not hasattr(os, "fork"), reason="needs os.fork")


def run(code):
    subprocess.run([sys.executable, "-W", "ignore", "-c", SETUP + code], check=True, timeout=120)


@pytest.mark.skipif(not HAVE_NUMBA, reason="needs numba")
def test_the_parallel_version_runs_in_a_normal_process():
    # threading_layer raises an error until a parallel loop has run in the process.
    code = """
import numba
from freefermions import CorrelationFunctions, XYHamiltonian

CorrelationFunctions(XYHamiltonian(8, 1.0, 0.3, 0.5, pbc=False)).xx_correlator_matrix()
numba.threading_layer()
"""
    subprocess.run([sys.executable, "-c", code], check=True, timeout=120)


def test_several_python_threads():
    run("check_from_threads()")


@pytest.mark.skipif(not hasattr(signal, "setitimer"), reason="needs signal.setitimer")
def test_signal_handler_during_a_kernel():
    run("""
done = []
signal.signal(signal.SIGALRM, lambda *_: done.append(check()))
for _ in range(3):
    signal.setitimer(signal.ITIMER_REAL, 0.005)
    result = large.xx_correlator_matrix()  # the signal arrives here
    np.testing.assert_allclose(result, expected_large, rtol=0, atol=1e-13)
while len(done) < 3:
    time.sleep(0.01)
""")


@needs_fork
def test_fork_while_another_thread_is_in_a_kernel():
    run("""
results = []
thread = threading.Thread(target=lambda: results.append([large.xx_correlator_matrix() for _ in range(5)]))
thread.start()
time.sleep(0.01)
pid = os.fork()
if pid == 0:
    signal.alarm(30)  # stops the child if it hangs
    check()
    os._exit(0)
assert os.waitpid(pid, 0)[1] == 0
thread.join()
np.testing.assert_allclose(results[0], [expected_large] * 5, rtol=0, atol=1e-13)
check()
""")


@needs_fork
def test_forked_processes_never_run_the_parallel_version():
    # On Linux OpenMP stops a forked process that runs a parallel loop after its parent did.
    run("""
_kernels._parallel_lock = LockOfTheParent()
with multiprocessing.get_context("fork").Pool(2) as pool:
    pool.map_async(check_from_threads, range(4)).get(timeout=60)
check()
""")

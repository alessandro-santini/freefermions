# Performance

The most expensive quantities are the XX correlation matrix, which needs one
Pfaffian per pair of sites, and the entropy profile, which needs the eigenvalues
of one matrix per block. Both loops are compiled with
[numba](https://numba.pydata.org) and run in parallel. The correlation of a
single pair, the entropy of a single block and the sampling of the occupations are
compiled too. Everything else is numpy.

| XX matrix | numpy | numba (8 cores) |
|---|---|---|
| L = 64 | 0.6 s | 0.03 s |
| L = 128 | 11.6 s | 0.8 s |

- **First call**: each of these functions is compiled the first time it is
  called, which takes up to about three seconds. The compiled code is saved on
  disk, so later sessions load it in about a tenth of a second.
  Where no folder is writable, every new process compiles again:
  `NUMBA_CACHE_DIR` sets another folder.
- **Threads**: the parallel loops use all the cores. To use fewer, set the
  environment variable `NUMBA_NUM_THREADS=4` before starting Python. Within this
  limit, `numba.set_num_threads(2)` changes the number for the Python thread that
  calls it. If several Python threads call the loops, they run one at a time. Do
  not run parallel numba code of your own at the same time in another thread: on
  macOS numba stops the process.
- **Processes**: each worker of a `multiprocessing` pool started with `fork` uses
  one core. On Python 3.14 this holds also for `forkserver`, if the main module
  imports freefermions. A `fork` while another thread compiles numba code, yours
  included, can leave the new process waiting forever: start the pool before the
  threads, or use `spawn`.
- **Without numba** the same code runs on numpy, with the same results within
  rounding errors. This happens by itself when numba is missing or does not load,
  in the second case with a warning. `freefermions.correlators.HAVE_NUMBA` tells
  which version is running. Where numba cannot be installed, use
  `pip install matplotlib numpy tqdm`, then `pip install --no-deps freefermions`.

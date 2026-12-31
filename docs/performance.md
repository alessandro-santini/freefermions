---
description: Times of the main functions for chains of 100 and 200 sites, and how freefermions uses numba, threads and processes.
---

# Performance

Times with numba for an open Ising chain, on an Apple M3 with 8 cores:

| | L = 100 | L = 200 |
|---|---|---|
| Ground state | 1.4 ms | 6.6 ms |
| Ground state, complex A and B | 6.8 ms | 32 ms |
| Entropy profile | 4 ms | 0.02 s |
| XX matrix | 2.4 ms | 0.03 s |
| Quench, 100 points of `tlist` | 0.04 s | 0.19 s |
| Ramp, T = 10 | 0.9 s | 4.9 s |

The field goes from 2 to 0.5 in the quench and in the ramp. The times include the
energy, and in the quench the magnetization. In a ramp `sesolve` spends most of
the time on the steps, whose number depends on the option `atol`: with 1e-4 in
place of the default 1e-6 this ramp takes 0.4 s and 2.2 s. The option bounds the
error, which is much smaller here: for L = 100 the elements of the final
covariance matrix are right within 2e-9 with 1e-6, and within 2e-8 with 1e-4.

By default there are at least 100 steps. When `atol` allows fewer, as in a smooth
drive, a longer `max_step` saves time: with `atol` = 1e-4 and `max_step` = 1 the
ramp for L = 100 needs 68 steps in place of 101, a third less time, and the error
is 1e-7.

The XX matrix needs one elimination per first site, which gives the Pfaffians of
all its pairs, and the entropy profile the eigenvalues of one matrix per block,
in a pure state that of the smaller of the two parts of the chain.
The two loops are compiled with [numba](https://numba.pydata.org) and run in
parallel, and so do the shots of `sample_occupations` and `stabilizer_entropy`. The
correlation of a single pair, the parity and the measurement of one site are
compiled too. The rest is numpy.

| XX matrix | numpy | numba |
|---|---|---|
| L = 64 | 0.03 s | 0.0008 s |
| L = 128 | 0.24 s | 0.006 s |

## First call

Each of these functions is compiled the first time it is called, which takes up
to about five seconds. The compiled code is saved on disk, so later sessions
load it in about a tenth of a second. Where no folder is writable, every new
process compiles again: `NUMBA_CACHE_DIR` sets another folder.

## Threads

The parallel loops use all the cores. To use fewer, set the environment variable
`NUMBA_NUM_THREADS` before starting Python; `numba.set_num_threads` lowers the
number further for the Python thread that calls it. Calls from several Python
threads run one at a time. Do not run parallel numba code of your own in another
thread at the same time: on macOS numba stops the process.

## Processes

Each worker of a `multiprocessing` pool started with `fork` uses one core. On
Python 3.14 this holds also for `forkserver`, if the main module imports
freefermions. A `fork` while another thread compiles numba code, yours included,
can leave the new process waiting forever: start the pool before the threads, or
use `spawn`.

## Without numba

Without numba the same code runs on numpy, with the same results within rounding
errors. This happens by itself when numba is missing or does not load, in the
second case with a warning. `freefermions.correlators.HAVE_NUMBA` tells which
version is running. Where numba cannot be installed, use
`pip install matplotlib numpy tqdm`, then
`pip install --no-deps freefermions`.

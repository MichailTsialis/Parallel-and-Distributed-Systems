# Machine and timing method

## Development machine (GitHub Codespace, 2-core type)
- Processor: Intel Xeon Platinum 8370C @ 2.80 GHz (Ice Lake server), AVX-512
- vCPUs: 2 = **1 physical core x 2 hyperthreads** (lscpu: Core(s) per socket 1, Thread(s) per core 2)
- Memory: 8 GB (MemTotal 8131860 kB)
- OS: Ubuntu 24.04.3 LTS, kernel 6.8.0-1070-azure (virtual machine, shared host)
- Compilers: gcc 13.3.0 (sequential, OpenMP, Pthreads); OpenCilk 3.0.0 clang 19.1.7 (OpenCilk)
- Flags: see `src/Makefile` (`-O3 -march=native`, OpenMP `-fopenmp`, Pthreads `-pthread`, OpenCilk `-fopencilk`)
- matio 1.5.26 (file reading only)

Consequence: on this machine p = 2 means two hyperthreads of ONE core. They share the
core's execution units and caches, so speedups above ~1.2-1.4 are not expected here.
The final measurements should be repeated on a machine with more physical cores
(`scripts/run_all.sh` does everything on the machine it runs on and records lscpu).

## Timing method (applies to every number in results/raw/)
- Wall-clock time with `clock_gettime(CLOCK_MONOTONIC)` around each phase separately:
  P (bisection + symmetrize), attraction, tree construction (bounding box, Morton codes,
  radix sort, level-by-level build), centers of mass, walk (incl. division by Z), gradient
  assembly, and total (sum of phases).
- File reading excluded. Memory allocation of output arrays done before the timed loop.
- 1 warm-up repeat discarded, then R >= 5 timed repeats; tables report the median, with
  min and max kept in the raw CSV.
- Nothing else running (checked with `uptime` load before each batch; recorded in EXPERIMENTS.md).

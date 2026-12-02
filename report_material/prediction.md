# Prediction for coPapersDBLP (written and committed BEFORE any run on it)

Inputs used: only the timings and diagnostics of k49_norm_10NN and com-Amazon on the dev
machine (results/raw/timings_codespaces-cdadf9.csv R=10 batch, results/raw/diag_k49_amazon.csv)
and the README's description of coPapersDBLP:
n = 540,486; edges = 15,245,729 (nnz = 30,491,458 stored entries); unweighted; degree
min / median / max = 1 / 34 / 3,299. Nothing about coPapersDBLP has been run (only a data
sanity check in stage 1: rows sorted, pattern symmetric, w = 1).

Ratios to com-Amazon: n x 1.614, nnz x 16.47, mean degree 56.4 vs 5.53 (x 10.2).

## Model per phase (sequential, gcc, p = 1)

| phase | model | basis | predicted |
|---|---|---|---|
| P | unweighted -> no bisection (like Amazon, unlike k49). cond 2.65 ns/nnz + symmetrize 38.1 ns/nnz (Amazon, diag) | x nnz | 0.08 + 1.16 = **1.24 s** |
| attraction | 5.85 ns per stored entry (Amazon: Y not in L2) | x nnz | **0.178 s** |
| build | 79 ns per point (Amazon 26.5 ms / 334,863) | x n | **0.043 s** |
| COM | Amazon 1.1 ms | x n | **0.0018 s** |
| walk | time per point = a + b log2 n fitted to k49 (2.00 us at log2 n = 15.23) and Amazon (2.68 us at 18.35): +0.218 us per doubling; log2 540,486 = 19.04 -> 2.83 us | x n | **1.53 s** |
| gradient | Amazon 1.1 ms | x n | **0.0018 s** |
| total | sum | | **3.0 s** |

At p = 2 (two hyperthreads of one core; speedups taken from Amazon, the closer graph:
P 1.53, attraction 1.02, build 1.19, COM 1.4, walk 1.27, gradient 1.2), best of the
versions about:
P 0.81 s, attraction 0.175 s, build 0.036 s, COM 0.0013 s, walk 1.21 s, gradient 0.0015 s,
**total 2.23 s** (speedup 1.34).

OpenCilk: build x 0.63 (clang compiler effect measured on both graphs) -> 0.027 s at p = 1.

## Uncertainty (stated before measuring)
- **P (symmetrize)**: per-entry cost depends on locality of the row j that is searched. Amazon
  (38 ns) and k49 (25 ns) bracket it if coPapersDBLP's ordering is like theirs; rows are
  10x longer, so each binary search takes ~3 more steps, but within one row (1-4 cache lines),
  so more misses per entry is not expected. Range 0.75-1.8 s.
- **attraction**: between k49's 2.4 ns/nnz (good locality) and Amazon's 5.85 (poor). Long rows
  amortize the row overhead and if neighbors of a paper are close in index (co-authorship
  clusters) y_j hits cache more often. Range 0.075-0.18 s; the prediction takes the pessimistic end.
- **walk**: two points cannot separate n log n from other growth; the per-point work also
  depends on how clustered Y0 is (unknown before reading Y0). Range 1.2-2.0 s.
- **degree skew** (1 to 3,299): at p = 2 with dynamic chunks of 64 rows, the largest row is
  3,299 / 30.5M = 0.01% of the work: no visible imbalance predicted at p = 2. With static blocks
  imbalance is possible if heavy rows are concentrated in one half of the index range.
- **memory**: nnz-sized arrays (W values 244 MB, P 244 MB, pc 244 MB, col 122 MB, plus the
  reader's copy) fit in 8 GB.

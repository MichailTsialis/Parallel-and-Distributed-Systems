# Decisions (append-only)

## 2026-12-02 — Keep the provided reader; own CSR copy with 32-bit column indices
What: read with `starter/data.c` (matio), then copy W into our own CSR (int64 row pointers,
int32 column indices, double values). W is symmetric, so CSC = CSR.
Why: half the index traffic in the sparse product (attraction is memory bound); n < 2^31
for every graph of "about a million nodes".
Evidence: all three graphs checked (scratch program): rows sorted, pattern symmetric with
equal values, no diagonal; unweighted graphs have all w = 1.
Alternatives rejected: int64 indices from the reader (twice the bytes per edge).

## 2026-12-02 — P: bisection on beta, start 1, double until bracketed  (commit 94449f1)
What: per row, l_j = log(w_j / max w) <= 0; H(beta) = log S - beta sum p_j l_j; start beta = 1,
double while no upper bound, then halve the bracket; stop |H - log u| < 1e-5 or 200 steps.
Uniform rows (u >= d_i or all w equal): p = 1/d_i, beta = 0, as in the reference files.
Why: README rule; log-ratios avoid overflow; H is monotone in beta so bisection always converges.
Evidence: k49 beta max abs err 1.2e-4, rel 4.5e-6; F_attr rel err 1.3e-5 (README: ~1e-4).
Unweighted graphs: beta and F_attr exact (com-Amazon F_attr 3.4e-15).

## 2026-12-02 — p_{i|j}: binary search in row j  (commit 94449f1)
What: for entry (i,j) find (j,i) by binary search in row j (rows sorted, pattern symmetric).
Why: embarrassingly parallel (no shared cursor), no extra nnz-sized index array.
Alternative rejected: precomputed transpose map with a per-row cursor (sequential fill or atomics).
Cost: O(nnz log d). Evidence of its cost: see EXPERIMENTS (P on com-Amazon is all symmetrize).

## 2026-12-02 — Attraction fused: A_ij computed on the fly inside the row loop  (commit 94449f1)
What: F_i = sum_j p_ij/(1+d_ij^2) (y_i - y_j), one pass per row; A never stored.
Why: README; avoids writing and re-reading an nnz-sized array (memory bound kernel). Rows are
independent: parallel over rows needs no synchronization.

## 2026-12-02 — Quadtree: adaptive, built from Morton codes, level by level  (commit 94449f1)
What: bounding square, 2 x 21-bit grid coordinates, Morton code, LSD radix sort (4 passes of
11 bits), then nodes created one level at a time: each node with > m points is split into its
non-empty quadrants by 3 binary searches in its sorted range; children contiguous; a prefix sum
of child counts places the next level. Centers of mass bottom-up, level by level.
Why: adaptive (clusters in Y0 do not crowd fixed cells), yet every step is a flat parallel loop
(codes, radix sort blocks, nodes of a level), the same in all three models; sorted points make
leaves contiguous in memory and consecutive points walk similar cells (cache locality).
Alternatives rejected: fixed-depth grid (README: clustered points crowd cells; com-Amazon has
25,057 exactly duplicated points in Y0); pointer-based recursive insertion (hard to parallelize
without locks).
Depth cap 21: cells cannot be split below side/2^21; leaves there may exceed m. Needed because
com-Amazon has exact duplicate points (11 leaves over capacity at m=16, max 50 points).

## 2026-12-02 — Leaf capacity m = 16  (commit 94449f1)
Evidence: EXPERIMENTS "leaf capacity sweep": walk time is flat for m = 8..32 and rises on both
sides (k49: 95 ms at m=1, 75 ms at m=16, 292 ms at m=256; com-Amazon: 1.04 s, 0.89 s, 2.47 s).
Among the flat region m = 16 has half the nodes of m = 8 (less build/COM work, less memory).
Error vs reference barely depends on m (Frep 9.1e-3..9.2e-3 for m <= 64): it is set by theta.

## 2026-12-02 — Cell criterion with the diagonal, squared; self-interaction  (commit 94449f1)
What: accept a cell if diag^2 < theta^2 d^2 (no sqrt), diag of level l = sqrt(2) side/2^l.
Self: a cell containing y_i has d <= diag, so it is never accepted for theta < 1; at leaves j = i
is skipped. Direct sum: loop over all j including i (adds exactly 1 to Z), subtract 1: no branch,
so the loop vectorizes.

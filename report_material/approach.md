# Approach (draft, matches the code as implemented)

Code: `src/core.h` (data structures and per-item kernels, shared), `src/seq.c`, `src/omp.c`,
`src/pth.c`, `src/cilk.c` (how the items are distributed), `src/main.c` (driver: reading,
timing, checks, output). The four versions call the same per-item kernels, so they compute
the same thing; only the order of the Z summation differs.

## Data structures
- **W and P in CSR** (`csr_t`): int64 row pointers, int32 column indices, double values.
  W is symmetric, so the CSC arrays of the .mat file are its CSR arrays. P shares the row
  pointers and column indices of W (same pattern); only the values differ.
- **Y**: 2 x n, stored point by point (x_i, y_i adjacent): one cache line holds 4 points.
- **Quadtree** (`tree_t`): an array of 32-byte nodes (center of mass, first point, number of
  points, first child, number of children, level), stored level by level; the children of a
  node are contiguous. The points are copied in Morton (Z-order) order (`Ys`), with `perm`
  mapping sorted position to original index, so the points of every cell are a contiguous
  range of `Ys`.

## Step 1: P
For every row independently: find the largest weight, take l_j = log(w_j / w_max) <= 0, and
bisect on beta: H(beta) = log S - beta * sum_j p_j l_j with S = sum_j exp(beta l_j). Start at
beta = 1, double while there is no upper bound, then halve the bracket; stop when
|H - log u| < 1e-5 (at most 200 steps). Uniform rows (u >= d_i, or all weights equal) get
p = 1/d_i and beta = 0 without any search: both unweighted graphs are entirely uniform.
Symmetrization: for entry (i, j), the position of (j, i) is found by binary search in row j;
p_ij = (p_{j|i} + p_{i|j}) / 2n. Cost: O(nnz x bisection steps) exp() for weighted rows,
O(nnz log d) for the symmetrization.

## Step 2: attraction (sparse x dense)
One pass per row i: for each neighbor j, A_ij = p_ij / (1 + |y_i - y_j|^2) is computed on the
fly and A_ij (y_i - y_j) accumulated; this is row i of (D - A) Y^T without storing A. Per edge:
read the column index (4 B) and p_ij (8 B) sequentially, and y_j (16 B) at a random place.
Rows are independent: no synchronization.

## Step 3: quadtree and Barnes-Hut
1. **Bounding square** of the points (min/max reduction), slightly enlarged.
2. **Morton codes**: grid coordinates (qx, qy) on a 2^21 x 2^21 grid, bits interleaved, so
   the code's 2-bit digit l says which quadrant the point is in at level l+1.
3. **Radix sort** of (code, index) pairs: LSD, 4 passes of 11 bits; each pass = histogram
   per block, exclusive scan over (digit, block), stable scatter.
4. **Nodes, level by level.** The root holds all n points. For each node of the current level
   (independent): if it has <= m points (m = 16) or is at depth 21, it is a leaf; otherwise
   its range of sorted points is split into the 4 quadrants by 3 binary searches on the
   digit of that level, and the number of non-empty quadrants is recorded. A prefix sum of
   these counts gives where each node's children go in the next level; a second loop writes
   them. Repeat until a level has no internal nodes.
5. **Centers of mass**, bottom-up level by level: a leaf averages its points, an internal node
   averages its children's centers weighted by their counts.
6. **Walk**, independently for every point (in Morton order, so neighbors in the loop walk
   similar cells): an explicit stack starting at the root; a cell is accepted as one body if
   diag^2 < theta^2 d^2 (diag: the cell diagonal), contributing N_cell (1+d^2)^-1 to Z and
   N_cell (1+d^2)^-2 (y_i - y_cell) to the force; otherwise a leaf adds its points one by one
   (skipping y_i itself), and an internal node pushes its children. A cell containing y_i is
   never accepted when theta < 1 (d <= diag), so skipping j = i at the leaf is the only
   self-interaction test needed. Z is the sum of the per-point contributions; the forces are
   divided by Z once at the end.

**Direct O(n^2) sum** (for comparison): for each i, loop over all j including i (that term
adds exactly 1 to Z and 0 to the force), then subtract 1; the loop has no branch and vectorizes.

## Step 4: gradient
grad_i = 4 (F_attr_i - F_rep_i), elementwise.

## Parallelization
The same decomposition in all three models (the per-item kernels are shared):

| phase | parallel loop over | load per item | sequential part |
|---|---|---|---|
| P, conditional | rows | O(d_i x bisection steps); 0 search for uniform rows | - |
| P, symmetrize | rows (after a barrier) | O(d_i log d_j) | - |
| attraction | rows | O(d_i) | - |
| build: bounding box | p blocks of points | n/p | combine p partial min/max |
| build: Morton codes | points | O(1) | - |
| build: radix sort, 4 passes | p blocks | n/p | offsets: 2048 x p additions per pass |
| build: copy sorted points | points | O(1) | - |
| build: each level | nodes of the level (2 loops) | O(log count) | prefix sum of child counts |
| centers of mass | nodes of a level, bottom-up | <= m points or <= 4 children | levels < 1024 nodes |
| walk | points (Morton order) | cells visited + leaf points (varies) | 1/Z scaling is parallel too |
| gradient | entries | O(1) | - |

Irregular loops (P, attraction, walk) need load balancing: degrees range from 1 to 3,299
(coPapersDBLP), and walks differ in length (max/mean ~1.4-2.4 points per walk).

- **OpenMP**: `parallel for` with `schedule(runtime)` for the irregular loops (static blocks or
  dynamic chunks of 64, chosen at run time), `schedule(static)` otherwise; `reduction(+:Z)`,
  `reduction(min/max)` for the bounding box; the radix sort runs in one parallel region with
  barriers and a `single` for the offsets; `if (nl >= 1024)` keeps small tree levels serial.
- **Pthreads**: a persistent pool (p-1 workers created once; the main thread is thread 0), one
  barrier to start a job and one to finish it, and our own parallel-for: static blocks, or
  dynamic chunks taken with an atomic fetch-and-add on a shared counter. Sums use per-thread
  slots padded to a 64-byte cache line (no false sharing), added by thread 0 afterwards. The
  radix sort is one job with three internal barriers per pass.
- **OpenCilk**: `cilk_for` (recursive splitting and work stealing balance the irregular loops
  with no schedule parameter), a `cilk_reducer` for Z, explicit per-worker blocks for the
  bounding box and radix histograms. The worker count is set with CILK_NWORKERS (the program
  restarts itself if needed, because the runtime reads it before main).

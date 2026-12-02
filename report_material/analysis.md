# Analysis (draft; every number from results/ via scripts/analyze.py or the notes)

Evidence levels: MEASURED (a measurement made for this purpose), INFERRED (follows from
measurements and the cost model), GUESS (plausible, untested; each has a follow-up).

Machine caveat: the development codespace has ONE physical core with two hyperthreads
(report_material/machine.md). p = 2 there means two hardware threads sharing one core's
execution units, L1 and L2; p = 4 oversubscribes. Speedups on it are bounded by what
hyperthreading gives (typically 1.0-1.5x), and run-to-run noise is 10-40%
(EXPERIMENTS "host noise"). Conclusions about scaling with many cores need the final run on
a larger machine; what can be concluded here is listed per phase.

## Accuracy and the tree (all sequential, deterministic)
- **Correctness.** k49: beta max abs error 1.2e-4 (relative 4.5e-6), F_attr 1.3e-5;
  com-Amazon: beta exact, F_attr 3.4e-15. theta = 0 reproduces the direct O(n^2) sum to
  1e-14 (k49 and Amazon subsets). MEASURED.
- **theta.** F_rep error vs reference ~ 0.036 theta^2 on both graphs (1.0e-4 at 0.1, 9.1e-3 at
  0.5, 3.4e-2 at 0.9); walk time falls 10x (k49) to 35x (Amazon) from theta 0.1 to 0.9. The
  theta^2 law: a cell replaced by its center of mass has no dipole error; the leading error is
  the quadrupole, relative size (r/d)^2 < theta^2. MEASURED (numbers), INFERRED (law).
- **Leaf capacity m.** Walk time flat for m = 8-32, worse on both sides (k49: m=1 95 ms,
  m=16 75 ms, m=256 292 ms; Amazon: 1.04 s, 0.89 s, 2.47 s). Small m: deep tree, many cell
  visits (each a stack pop, a criterion test, a random node access); large m: every opened
  leaf adds all its points one by one. m = 16 chosen (half the nodes of m = 8, same time).
  Accuracy does not depend on m (theta sets it). MEASURED.
- **Walk cost per point** (m = 16, theta = 0.5): k49 357 cells + 223 leaf points on
  average; Amazon 530 + 216. The ratio of total work, (n x per-point work) Amazon/k49 = 11.2,
  matches the measured walk-time ratio 11.8. MEASURED / INFERRED.
- **Direct vs Barnes-Hut.** Full k49: direct 1.91 s, BH (build + COM + walk) 79 ms
  sequentially: BH 24x faster (29x at p = 2). Crossover at n ~ 750 points (random subsets of
  k49): below it the direct sum is faster. BH theta = 0.5 vs exact: F_rep 9.2e-3, Z 5.1e-3.
  MEASURED.

## Per phase (dev machine, tables/timings_codespaces-cdadf9.md, R = 10, medians)

Sequential times (ms), k49 / com-Amazon: P 108 / 83, attraction 1.5 / 10.2, build 2.4 / 26.5,
COM 0.1 / 1.1, walk 77 / 897, gradient 0.1 / 1.1, total 199 / 1025.
The walk dominates com-Amazon (87%); P dominates k49 (54%), because only k49 is weighted.

### P (bisection + symmetrize)
- Cost model: weighted rows cost d_i x (bisection steps + 2) exp(); unweighted (uniform)
  rows cost nothing but the symmetrization, nnz binary searches into other rows.
  k49: 16.4 steps on average, 10.8M exp(), 90 ms conditional + 15 ms symmetrize.
  Amazon: 5 ms conditional (writing 1/d) + 70 ms symmetrize (38 ns per entry). MEASURED.
- Speedup at p = 2: k49 1.04 (exp is compute: two hyperthreads share one floating-point
  pipeline), Amazon 1.5 (the binary searches wait on cache misses, and a second hyperthread
  can issue its own misses meanwhile). INFERRED (from the split above and the hyperthread
  model; no hardware counters available).
- Load balance: rows have very different cost (degree 1 to 551 here, to 3,299 in
  coPapersDBLP; uniform rows skip the bisection). Busy-time counters (OpenMP, Amazon, p = 2):
  max/mean 1.03 dynamic, 1.02 static. MEASURED. On many cores a static split would put
  heavy rows together; dynamic chunks / work stealing are the safe default.

### Attraction (sparse x dense)
- O(nnz): 2.4 ns per stored entry on k49 (Y = 0.6 MB fits L2), 5.9 ns on Amazon (Y =
  5.4 MB does not; median |i - j| = 96k, so y_j is a cache miss). MEASURED (times), INFERRED
  (cache explanation).
- Speedup at p = 2: none (1.0-1.07): the kernel is memory bound and the two hyperthreads
  share the same L1/L2 and memory path; also 1.5-10 ms total, close to the cost of starting
  the loop. MEASURED / INFERRED.
- What limits it on many cores: memory bandwidth and latency of the y_j gathers, and rows of
  very different length (coPapersDBLP: degree 1 to 3,299) -> dynamic scheduling or
  splitting by nnz instead of by rows.

### Tree construction
- O(n) work: bounding box, Morton codes, 4 radix passes, copy, then per level O(nodes x log).
  k49 2.4 ms, Amazon 26.5 ms (79 ns per point). Compiler matters: clang builds 1.6x faster
  than gcc (OpenCilk's p = 1 build 16.6 ms is the compiler, not the runtime). MEASURED.
- Speedup at p = 2: 1.1-1.2. Sequential parts: the radix offsets (2048 x p per pass) and the
  per-level prefix sum, plus ~22 levels x 2 parallel loops whose start/stop overhead is
  comparable to the work of the small levels. INFERRED.
- Amazon reaches the depth limit (22 levels) because of 25,057 exactly duplicated points
  in Y0 (11 leaves above capacity, at most 50 points). MEASURED.

### Centers of mass
- O(nodes), 0.1 / 1.1 ms: negligible; bottom-up, one parallel loop per level (levels with
  < 1024 nodes serial). No conclusion about scaling possible at this size.

### Walk
- n x (cells visited + leaf points): k49 357 + 223, Amazon 530 + 216 per point (m = 16,
  theta = 0.5). Time per point 2.0 us (k49), 2.7 us (Amazon): grows with log n (deeper tree)
  and with cache misses on the larger tree (Amazon 63k nodes x 32 B = 2 MB > L2). MEASURED
  (counters), INFERRED (cache part).
- Speedup at p = 2: 1.15-1.25 (k49), 1.26-1.35 (Amazon); p = 4 no better. The walk is
  arithmetic plus dependent node loads; a second hyperthread fills some of the stall cycles.
  Imbalance: max/mean per-point work 1.4-2.4 but neighbors in Morton order have similar
  work, and busy counters show max/mean 1.000-1.004 -> no imbalance at p = 2. MEASURED.
- Expected on many cores: embarrassingly parallel over points, read-only shared tree; should
  scale nearly linearly until memory latency/bandwidth of the node and point reads limits it.
  GUESS (to test on a larger machine).

### Gradient
- 2n subtractions, 0.1 / 1.1 ms, memory bound; negligible.

### The three models
- At p = 1, Pthreads and OpenMP equal seq within noise (pool / runtime overhead not visible);
  OpenCilk p = 1 differs only by the compiler (build). MEASURED.
- At p = 2 the three are within noise of each other (Amazon totals 755-801 ms). Static vs
  dynamic: no difference beyond noise; the busy counters show why (imbalance < 3%).
  MEASURED. Differences between models are not resolvable on this machine.

## coPapersDBLP (n = 540k, 30.5M entries; see prediction_vs_measurement.md)
- seq total 2.69 s: P 1.10 s (41%), walk 1.43 s (53%), attraction 0.10 s. P matters here only
  because nnz is 30.5M (symmetrize, 33 ns per entry), not because of bisection (unweighted).
- p = 2 dynamic: total speedup 1.29-1.37; P 1.5-1.6x (latency bound, overlapped by the second
  hyperthread), attraction 1.5x, walk 1.15-1.3x.
- **Degree skew** (1..3,299): static blocks give per-thread busy max/mean 1.42 (P) and 1.37
  (attraction) at p = 2 and are 22-37% slower in P; dynamic chunks (64 rows) 1.01 / 1.00.
  MEASURED. On many cores the effect grows (more blocks, the heavy rows concentrate in fewer of
  them); dynamic/work stealing, or splitting rows by nnz, is required.
- **Locality**: node order matters as much as size: median |i - j| = 70 (DBLP) vs 96k (Amazon)
  makes the attraction 2.3x cheaper per entry (2.57 vs 5.85 ns) and symmetrize 15% cheaper.
  MEASURED. (Reordering Amazon, e.g. by Morton order of Y or by RCM, would be the experiment to
  confirm causality; not done.)

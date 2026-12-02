# Experiments (append-only; template in CLAUDE.md 4.1)

## 2026-12-02 13:15 — First sequential check, all phases   (commit 94449f1)
Question:      does the sequential pipeline reproduce the reference?
Setup:         k49_norm_10NN and com-Amazon, seq, p=1, theta=0.5, m=16, 3 repeats
Machine/state: 2 vCPU codespace, nothing else running
Result:        k49: beta abs 1.2e-4 (rel 4.5e-6), Fattr 1.3e-5, Frep 9.1e-3, Z 5.0e-3.
               com-Amazon: beta 0, Fattr 3.4e-15, Frep 8.1e-3, Z 4.8e-3.
               Times k49: P 96 ms, attr 1.7 ms, build 2.3 ms, COM 0.1 ms, walk 66 ms.
               com-Amazon: P 69 ms, attr 9.3 ms, build 24 ms, COM 1.0 ms, walk 809 ms.
Explanation:   Errors within README targets. beta error ~1e-4 absolute is the bisection tolerance
               (|dH| < 1e-5 maps to a beta error depending on dH/dbeta). Frep/Z errors are the
               theta=0.5 approximation (see the theta=0 test below). Walk dominates com-Amazon;
               P dominates k49 (exp() in 2 x nnz x ~20 bisection steps).
Evidence:      MEASURED (errors); INFERRED (P cost from exp count).
Follow-up:     count bisection steps per row (cheap) -> done in stage 8 analysis.

## 2026-12-02 13:18 — theta = 0 against brute force   (commit 94449f1)
Question:      is the tree walk exact when every cell is opened?
Setup:         seq, theta=0, k49 random subset 5000 points (m=1,4,16), com-Amazon subset 20000
               (m=8), full k49 (m=16); compared with the direct O(n^2) sum
Result:        Frep rel diff 7.4e-15..3.3e-14, Z 1.3e-15..1.3e-14 in all cases.
               Full k49 direct vs reference: Frep 1.18e-4, Z 8.7e-5.
Explanation:   theta=0 reproduces the exact sum to round-off: tree, self-skip and Z normalization
               are right. The reference itself (BH at theta=0.1) is 1e-4 away from exact, so our
               theta=0.5 error (~9e-3) is ~100x the reference's own error: it measures our approximation.
Evidence:      MEASURED
Follow-up:     none needed

## 2026-12-02 13:25 — Leaf capacity sweep   (commit 94449f1)
Question:      which leaf capacity m minimizes tree + walk time?
Setup:         seq p=1, theta=0.5, m in {1,2,4,8,16,32,64,128,256}, 5 repeats + 1 warm-up,
               k49_norm_10NN and com-Amazon. Raw: results/raw/sweep_m.csv (tag sweep_m),
               errors: results/checks/sweep_m_checks.csv
Machine/state: load average 1.5 at start (previous runs of mine just finished); spread ~10%
Result (median walk / build, ms):
               k49:    m=1 95/4.2, 4 105/3.4, 8 79/2.5, 16 75/3.1, 32 82/2.3, 64 105/2.2, 128 148/2.5, 256 292/2.5
               Amazon: m=1 1040/60, 4 918/29, 8 870/31, 16 887/25, 32 933/26, 64 1028/26, 128 1507/23, 256 2469/24
Explanation:   small m: deep tree, many cells visited (each visit = stack ops, a criterion test and
               a random access to a node); large m: leaves are opened whole, and the leaf sum grows
               with m (points summed ~ m per opened leaf). Minimum where both are similar.
               Build time falls with m (fewer nodes) until the sort dominates (~25 ms Amazon).
Evidence:      MEASURED (times); INFERRED (cause), supported by walk counters below.
Follow-up:     counters per m would show the cells/points trade-off directly (cheap; optional).

## 2026-12-02 13:26 — Walk counters per point (m = 16)   (commit 94449f1)
Question:      how much work does each point's walk do; does it explain k49 vs Amazon times?
Setup:         seq, theta=0.5, m=16, --stats; files results/checks/walkstats_<graph>_m16.csv
Result:        k49:    cells min 169 mean 357 max 484; leaf points min 37 mean 223 max 375
               Amazon: cells min 242 mean 530 max 692; leaf points min 41 mean 216 max 514
Explanation:   work per point (cells + points) Amazon/k49 = 746/580 = 1.29; times n ratio 8.69
               gives 11.2x, measured walk ratio 887/75 = 11.8x. The walk time follows
               n x (cells + leaf points) per point; the remaining 5% is plausibly cache misses
               (Amazon's tree, 63k nodes x 32 B = 2 MB, exceeds L2 = 1.25 MB; k49's 240 kB fits).
               More cells per point for Amazon: larger n gives a deeper tree (log n).
               Max/mean per point ~1.4-2.4: moderate imbalance between points -> dynamic schedule.
Evidence:      MEASURED (counters, ratio); GUESS (cache part of the 5%).
Follow-up:     none planned for the 5% (within run-to-run spread).

## 2026-12-02 13:40 — Agreement of the four versions; race checks   (commit 32acd55)
Question:      do OpenMP, Pthreads, OpenCilk reproduce the sequential output?
Setup:         k49 and com-Amazon, p = 1, 2, 3, 3 repeats, --agree with results/outputs/<graph>.mat
Result:        beta and Fattr identical (0 difference); Frep and Z differ by <= 1.9e-14 relative
               (k49), <= 2.3e-15 (Amazon). Cilk p=1 and OpenMP/Pthreads static order: 0 difference.
               Cilksan (OpenCilk race detector): 0 races on the full k49 pipeline and on the
               --subset 3000 repulsion path. ThreadSanitizer could not run in this container
               (needs vm.mmap_rnd_bits lowered; not permitted) -> not done.
Explanation:   only the summation order of Z (reduction over threads) changes; beta, P, Fattr are
               computed per row by the same code, so they are bitwise identical.
Evidence:      MEASURED
Follow-up:     ThreadSanitizer on a machine where it runs (optional).

## 2026-12-02 13:35 — Direct O(n^2) vs Barnes-Hut, crossover in n   (commit b21f1e5)
Question:      how much faster is BH than the direct sum on k49, and below which n is direct faster?
Setup:         k49 Y0, random subsets of n' points (xorshift seed 1, partial Fisher-Yates),
               n' = 250..38547; repulsion only: BH = build + COM + walk (theta 0.5, m 16) vs direct
               (parallel, branch-free, vectorized). seq p=1, openmp p=1 and p=2; 5 repeats (9 near
               the crossover). Raw: results/raw/crossover.csv (tag crossover).
Machine/state: load 1.5 at start (my own previous runs), 2 vCPU
Result:        full k49: direct 1.91 s (seq) / 1.72 s (omp p=2) vs BH 79 ms / 60 ms: BH 24x faster
               (p=1), 29x (p=2). Ratio direct/BH: n=250 0.6, 500 0.8, 700 0.94, 800 1.23, 1000 1.3-1.4,
               2000 2.2-2.5, 4000 3.7-4.2, 8000 7-9, 16000 12-14. Crossover n ~ 750 (same for p=1, 2).
               BH theta=0.5 vs exact direct: Frep 9.2e-3, Z 5.1e-3. Direct vs reference: 1.2e-4.
Explanation:   direct is n^2 pairs at ~1.2-1.3 ns per pair (vectorized, no branches, all in L1/L2);
               BH costs n x (cells + leaf points) per point, ~ n log n, with a large constant (stack,
               criterion test, random node access) plus building the tree. The ratio grows ~ n/log n.
               At small n the tree is shallow and most cells are opened (few far cells exist), so BH
               does nearly the direct work plus overhead.
               Direct speedup p=2 vs p=1 only 1.11x: compute bound, two hyperthreads share one core's
               vector units.
Evidence:      MEASURED (times, crossover); INFERRED (causes, from cost model).
Follow-up:     on a many-core machine re-measure: the crossover should stay similar (both parallel).

## 2026-12-02 13:45 — theta sweep: accuracy vs time   (commit b21f1e5)
Question:      how does theta trade accuracy for time (README learning goal)?
Setup:         seq p=1, m=16, theta in {0.1,0.2,0.3,0.5,0.7,0.9}, 3 repeats, k49 and com-Amazon.
               Raw: results/raw/sweep_theta.csv, errors: results/checks/sweep_theta_checks.csv
Result (walk s / Frep err / Z err):
               k49:    0.1 0.757/1.0e-4/6.7e-5  0.2 0.291/1.0e-3/7.0e-4  0.3 0.171/2.6e-3/1.7e-3
                       0.5 0.075/9.1e-3/5.0e-3  0.7 0.045/1.8e-2/1.0e-2  0.9 0.029/3.4e-2/1.6e-2
               Amazon: 0.1 12.7/5.0e-5/8.1e-6  0.2 4.25/9.1e-4/6.2e-4  0.3 2.17/2.4e-3/1.6e-3
                       0.5 1.10/8.1e-3/4.8e-3  0.7 0.594/1.6e-2/9.6e-3  0.9 0.358/3.4e-2/1.6e-2
Explanation:   error ~ 0.036 theta^2 for Frep (both graphs): a cell replaced by its center of mass
               has no dipole error, the first neglected term is quadrupole, relative size (r/d)^2,
               and accepted cells have r/d < theta. Time falls ~ theta^-1.5..-2 (2-D: the number of
               cells of a given size accepted around a point scales with 1/theta^2, until leaves
               dominate). At theta = 0.1 our error vs the reference is 1e-4 / 5e-5: the reference is
               also theta = 0.1 but with a different tree (cell boundaries), so both carry ~1e-4.
Evidence:      MEASURED (numbers); INFERRED (theta^2 law: fits 0.1..0.9 within ~30%).
Follow-up:     none needed

## 2026-12-02 13:37 — First full timing batch (R=5): host noise   (commit dd5eeb7)
Question:      phase times vs p for all versions on k49 and com-Amazon (dev machine)
Setup:         scripts/run_timings.sh, PS="1 2 4", R=5, schedules dynamic/static; raw
               results/raw/timings_codespaces-cdadf9.csv (first batch, datetime 13:36-13:39)
Machine/state: load avg 1.66 at start (my previous runs had just finished); nothing else running
               (top: only shells)
Result:        k49 pthreads p=2 total 296 ms and opencilk p=1 300 ms vs seq 193 ms; rerun minutes
               later, same binaries: pthreads p=2 159-176 ms, opencilk p=1 194-205 ms, seq 188-225 ms.
Explanation:   not reproducible -> interference from other tenants of the shared VM host (2 vCPU
               codespace, steal time), not the code. Spread between batches 20-40% on k49 (short
               runs: 0.2 s), ~10% on com-Amazon (1 s).
Evidence:      MEASURED (rerun); INFERRED (cause: host noise; no steal-time counter recorded)
Follow-up:     rerun with R=10 (superseding batch, the analysis script uses the latest batch per
               configuration); final numbers on a dedicated larger machine. Do not draw conclusions
               from differences < 30% on k49 on this machine.

## 2026-12-02 13:50 — Timing batch R=10 (supersedes the R=5 batch)   (commit 02ecce9)
Question:      phase times vs p, all versions, k49 and com-Amazon, on the dev machine
Setup:         scripts/run_timings.sh, PS="1 2 4", R=10 + 1 warm-up, dynamic (chunk 64) and static
               for openmp/pthreads; raw results/raw/timings_codespaces-cdadf9.csv (second batch);
               table report_material/tables/timings_codespaces-cdadf9.md
Machine/state: load 2.2 at start (previous batch just ended), nothing else running
Result:        total speedup vs seq at p=2: k49 1.08-1.16, Amazon 1.28-1.36; p=4 (oversubscribed)
               no better than p=2. Phase speedups at p=2 (Amazon, best version): P 1.5, attraction
               ~1.0, build 1.2, walk 1.3. k49: P 1.04, walk 1.15-1.25, attraction 1.0.
               OpenCilk build at p=1 is 37% faster than seq (16.6 vs 26.5 ms).
Explanation:   see analysis.md per phase. Two hyperthreads share one core: compute-bound loops
               (exp in P on k49, the walk's arithmetic) gain little; latency-bound loops
               (symmetrize on Amazon: binary searches in random rows) gain most (hyperthreads overlap
               cache misses). Attraction is bandwidth/latency bound and too short (1.5-10 ms) to gain.
               Static vs dynamic: no difference beyond noise on this machine (imbalance < 3%, busy
               counters).
Evidence:      MEASURED (times); INFERRED (causes, with diagnostics below)
Follow-up:     repeat on a many-core machine (open question for the user)

## 2026-12-02 13:55 — Compiler effect: seq with gcc vs OpenCilk clang   (commit 02ecce9)
Question:      is OpenCilk's faster build (p=1) the runtime or the compiler?
Setup:         same seq.c compiled with gcc 13.3 (tsne_seq) and clang 19 (tsne_seq_clang), -O3
               -march=native, 7 repeats; raw results/raw/compiler.csv
Result:        build k49 2.29 -> 1.35 ms, Amazon 27.2 -> 17.3 ms with clang; other phases equal
               within noise (walk 74 vs 69 ms, 842 vs 808 ms).
Explanation:   the compiler: clang compiles the bit-interleaving loop (morton2) and/or the radix
               scatter better; OpenCilk's build gain is not due to work stealing.
Evidence:      MEASURED (compiler effect); GUESS (which loop)
Follow-up:     time codes vs sort separately per compiler (cheap) — not needed for the report's
               conclusions; noted as a caveat when comparing OpenCilk with the gcc versions.

## 2026-12-02 13:56 — P and attraction diagnostics (src/diag.c)   (commit 02ecce9)
Question:      what does P cost on a weighted vs an unweighted graph; what does attraction cost per edge?
Setup:         bin/diag, sequential, median of 5; raw results/raw/diag_k49_amazon.csv
Result:        k49: 34,098 of 38,547 rows bisected, mean 16.4 steps (max 22), 10.8M exp();
               conditional 90.3 ms (146 ns/nnz), symmetrize 15.2 ms (24.6 ns/nnz), attraction
               2.39 ns/nnz. Amazon: no bisection (all uniform): conditional 4.9 ms (2.65 ns/nnz),
               symmetrize 70.5 ms (38.1 ns/nnz), attraction 5.85 ns/nnz. Degrees: k49 10/14/40/551
               (min/median/p99/max), Amazon 1/4/27/549; median |i - j| over edges 11k (k49), 96k (Amazon).
Explanation:   k49's P is exp-bound: 10.8M exp+log at ~8 ns each. Amazon's P is the symmetrize
               lookup: for each entry, a binary search in row j = a random access far away (median
               index distance 96k, i.e. rowptr/col of row j not in cache): ~1-2 cache misses per
               entry. Attraction per edge reads y_j at random: Amazon's Y (5.4 MB) exceeds L2
               (1.25 MB), k49's (0.6 MB) fits -> 2.4x more per edge.
Evidence:      MEASURED (split, counts); INFERRED (miss counts from sizes; no hardware counters:
               perf not available in the codespace)
Follow-up:     none needed for the report

## 2026-12-02 14:20 — coPapersDBLP: correctness, timings, diagnostics   (commit 17a108c)
Question:      prediction check (CLAUDE.md section 6) and scaling on the largest graph
Setup:         seq run with checks/outputs; scripts/run_timings.sh coPapersDBLP (PS="1 2 4", R=10);
               bin/diag; OpenMP TSNE_BUSY=1 p=2 dynamic and static (3 repeats); --stats walk counters
Machine/state: load ~2-4 during the batch (only these runs; p=4 adds 4 threads)
Result:        see report_material/prediction_vs_measurement.md. seq total 2.69 s (pred 3.0), p=2
               1.96 s (pred 2.23); speedup 1.29-1.37 (dynamic), 1.16-1.22 (static).
               diag: 30.5M entries, deg 1/34/316/3299 (min/median/p99/max), median |i-j| 70,
               cond 1.6, sym 32.7, attr 2.57 ns/entry. Walk: cells 563, leaf points 200 per point.
               Busy max/mean (p=2): dynamic P 1.008 attr 1.000 walk 1.000; static P 1.416 attr 1.367.
               Tree: 125,672 nodes, 22 levels, 1,583 leaves over capacity (max 114 points): Y0 has
               coincident points here too.
Explanation:   in prediction_vs_measurement.md (locality explains attraction and P; walk work per
               point ~ Amazon's; static imbalance from degree skew).
Evidence:      MEASURED / INFERRED as labelled there
Follow-up:     none needed

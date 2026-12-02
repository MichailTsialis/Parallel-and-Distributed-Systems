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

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

## Per phase (filled from the timing runs)
(see below)

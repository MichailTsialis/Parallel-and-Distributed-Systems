# Open questions for the user

1. Push: the codespace token cannot write to github.com/MichailTsialis/Parallel-and-Distributed-Systems
   (403). Remote `origin` is set; run `git push -u origin main` with a personal access token, or
   grant the codespace access to that repo.
2. Multi-core: all measurements are on 1 physical core (2 hyperthreads). For real scaling
   curves, switch the codespace to 8-16 cores and run `scripts/run_all.sh` (~15-30 min).
3. Crossover experiment used random subsets of the k49 Y0 points (n' = 250..38,547). Confirm
   this is acceptable (the README does not say how to vary n).
4. ThreadSanitizer could not run here (needs vm.mmap_rnd_bits lowered, not permitted).
   Cilksan (OpenCilk) found no races.

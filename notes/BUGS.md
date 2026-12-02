# Bugs (append-only; template in CLAUDE.md section 5)

## 2026-12-02 — Pthreads crashed with SIGFPE at p = 1   (commit of fix 32acd55)
Symptom:        `tsne_pthreads ... -p 1` died with "Floating point exception (core dumped)",
                exit 136, no output; p = 2 and 3 were fine.
How noticed:    the agreement loop over p = 1, 2, 3 printed nothing for p = 1.
How found:      gdb is not installed; rebuilt with -O0 -fsanitize=address,undefined. The report
                pointed into glibc's pthread_barrier_wait called from sort_job (radix sort).
                par_init returned early when p = 1 ("no workers needed") BEFORE initializing the
                barriers, so sort_job waited on an uninitialized barrier (count 0 -> division by
                zero inside glibc).
Fix:            src/pth.c par_init: initialize the barriers always (a barrier of 1 thread returns
                at once), create workers only for p > 1; par_finish destroys them always.
Lesson:         test p = 1 of every parallel version (the "overhead vs sequential" baseline) as
                part of the agreement check, not only p >= 2.

## 2026-12-02 — OpenCilk ignored the requested number of workers   (commit of fix 32acd55)
Symptom:        with -p 1 and -p 3 the Cilk version printed "warning: 2 Cilk workers, 1 requested"
                (resp. 3): it always used 2 workers (= cores of the machine). Timings for p = 1
                looked like p = 2 (k49 walk 57 ms, faster than sequential 75 ms).
How noticed:    a consistency check added on purpose in par_finish compares
                __cilkrts_get_nworkers() with the requested p.
How found:      par_init called setenv("CILK_NWORKERS") assuming the runtime starts at the first
                cilk_for; in OpenCilk 3.0 the runtime is already initialized before main, so the
                variable was read before we set it.
Fix:            src/cilk.c par_init: if CILK_NWORKERS does not already equal p, set it and
                re-exec the same program (/proc/self/exe, same argv); main calls par_init before
                reading files so the restart costs nothing measurable.
Lesson:         never trust a thread-count setting without reading it back from the runtime;
                without the check every OpenCilk p = 1 number (and the speedups) would be wrong.

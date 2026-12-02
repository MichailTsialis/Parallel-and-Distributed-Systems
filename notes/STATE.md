# STATE (read first)

All stages done on the dev codespace (1 physical core, 2 hyperthreads):
- code: src/ (core.h kernels; seq.c, omp.c, pth.c, cilk.c; main.c driver; diag.c), `make -C src`
- outputs: results/outputs/<graph>.mat (beta, Fattr, Frep, Z, theta, leaf_capacity) for all 3 graphs
- checks: results/checks/ (seq_<graph>.txt, checks*.csv, walk stats, busy counters)
- raw data: results/raw/ (timings_<host>.csv, sweeps, crossover, compiler, diag)
- analysis drafts: report_material/ (approach, analysis, prediction, prediction_vs_measurement, machine)
- report: report/report.pdf (4 pages), report/slides.pdf (5 slides); sources report/*.tex
- regenerate: scripts/run_all.sh (everything) or scripts/run_all.sh --report (tables/figures/PDFs)

Open: push to GitHub blocked (403, codespace token); multi-core measurements not done
(OPEN_QUESTIONS.md). If run on a bigger machine: scripts/run_all.sh, then update the machine
paragraph and host name in report/report.tex (figure file names contain the host).

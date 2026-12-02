#!/usr/bin/env bash
# Everything, on the machine it runs on: build, correctness + saved outputs, agreement of the
# four versions, sweeps (leaf capacity, theta, direct-vs-BH crossover), timings, diagnostics,
# tables, figures, report and slides.
#   scripts/run_all.sh            full run (~30 min on 2 cores; faster on more)
#   scripts/run_all.sh --report   only regenerate tables, figures, report.pdf, slides.pdf
# Raw CSVs are appended to, never overwritten; the analysis uses the latest batch per configuration.
set -eu
cd "$(dirname "$0")/.."
if [ "${1:-}" != "--report" ]; then
  make -s -C src all ../bin/diag ../bin/tsne_seq_clang
  GRAPHS="k49_norm_10NN com-Amazon coPapersDBLP"
  echo "== correctness (seq), saved outputs"
  for g in $GRAPHS; do
    ./bin/tsne_seq data/$g -r 1 --out results/outputs/$g.mat --checks results/checks/checks.csv | tee results/checks/seq_$g.txt | grep reference
  done
  echo "== agreement of the parallel versions with seq (p = 2)"
  for g in $GRAPHS; do for v in openmp pthreads opencilk; do
    ./bin/tsne_$v data/$g -p 2 -r 1 --agree results/outputs/$g.mat | grep agreement | sed "s/^/$v /"
  done; done | tee results/checks/agreement_$(hostname -s).txt
  echo "== sweeps"
  for g in k49_norm_10NN com-Amazon; do for m in 1 2 4 8 16 32 64 128 256; do
    ./bin/tsne_seq data/$g -m $m -r 5 --csv results/raw/sweep_m.csv --checks results/checks/sweep_m_checks.csv --tag sweep_m >/dev/null
  done; for t in 0.1 0.2 0.3 0.5 0.7 0.9; do
    ./bin/tsne_seq data/$g -t $t -r 3 --csv results/raw/sweep_theta.csv --checks results/checks/sweep_theta_checks.csv --tag sweep_theta >/dev/null
  done; done
  for N in 250 500 600 700 800 900 1000 2000 4000 8000 16000 38547; do
    ./bin/tsne_seq data/k49_norm_10NN --subset $N --direct -r 5 --csv results/raw/crossover.csv --tag crossover >/dev/null
    ./bin/tsne_openmp data/k49_norm_10NN -p 2 --subset $N --direct -r 5 --csv results/raw/crossover.csv --tag crossover >/dev/null
  done
  echo "== timings"
  R=${R:-10} scripts/run_timings.sh $GRAPHS
  echo "== diagnostics"
  { for g in $GRAPHS; do ./bin/diag data/$g; done; } | awk 'NR==1||!/^graph/' > results/raw/diag_$(hostname -s).csv
fi
python3 scripts/analyze.py
make -s -C report

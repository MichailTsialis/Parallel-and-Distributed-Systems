#!/usr/bin/env bash
# Full timing runs on the machine this runs on.
#   scripts/run_timings.sh [graphs...]      (default: k49_norm_10NN com-Amazon)
# Environment: PS="1 2 4" thread counts (default: 1 2 4 ... up to 2 x nproc),
#              R=5 repeats (+1 warm-up), VERSIONS="seq openmp pthreads opencilk",
#              SCHEDS="dynamic static" (openmp/pthreads only), OUT=results/raw/timings_<host>.csv
# Every run appends rows to $OUT (never overwrites); the machine is described once
# per host in results/raw/machine_<host>.txt.
set -eu
cd "$(dirname "$0")/.."
make -s -C src all
HOST=$(hostname -s)
NP=$(nproc)
if [ -z "${PS:-}" ]; then PS=""; p=1; while [ $p -le $((2 * NP)) ]; do PS="$PS $p"; p=$((2 * p)); done; fi
R=${R:-5}
VERSIONS=${VERSIONS:-"seq openmp pthreads opencilk"}
SCHEDS=${SCHEDS:-"dynamic static"}
OUT=${OUT:-results/raw/timings_${HOST}.csv}
GRAPHS=${*:-"k49_norm_10NN com-Amazon"}
M=results/raw/machine_${HOST}.txt
{ date -Is; lscpu; free -g; gcc --version | head -1; /opt/opencilk-3.0.0/bin/clang --version | head -1;
  grep -E "^OPT|^CFLAGS" src/Makefile; } > "$M"
echo "host $HOST, nproc $NP, threads:$PS, load: $(cut -d' ' -f1-3 /proc/loadavg)" | tee -a "$M"
for g in $GRAPHS; do
  for v in $VERSIONS; do
    if [ "$v" = seq ]; then plist=1; else plist=$PS; fi
    for p in $plist; do
      if [ "$v" = openmp ] || [ "$v" = pthreads ]; then slist=$SCHEDS; else slist=dynamic; fi
      for s in $slist; do
        echo "== $g $v p=$p $s (load $(cut -d' ' -f1 /proc/loadavg))"
        ./bin/tsne_$v data/$g -p $p -s $s -r $R --csv "$OUT" --checks results/checks/checks_${HOST}.csv \
          --tag timing | grep -E "total|vs reference" | sed 's/^/   /'
      done
    done
  done
done

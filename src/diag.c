/* diag.c -- diagnostics for the analysis (sequential, not part of the four versions).
 *   diag data/<graph>        P sub-phases and bisection steps; attraction time per edge;
 *                            degree distribution; locality of neighbor indices.
 * Each sub-phase timed separately: median of 5 after 1 warm-up. */
#include "core.h"
#include "../starter/data.h"
#include <stdio.h>
#include <time.h>
static double now(void) { struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + 1e-9 * t.tv_nsec; }
static int cmpd(const void *a, const void *b) { double x = *(const double *)a, y = *(const double *)b; return (x > y) - (x < y); }
static int cmpl(const void *a, const void *b) { int64_t x = *(const int64_t *)a, y = *(const int64_t *)b; return (x > y) - (x < y); }
#define REP 5
int main(int argc, char **argv) {
  graph_t G; state_t S;
  if (argc < 2 || read_graph(argv[1], &G) || read_state(argv[1], &S)) return 1;
  const int64_t n = G.n;
  csr_t W = {n, G.nnz, G.colptr, malloc(G.nnz * sizeof(int32_t)), G.val};
  for (int64_t k = 0; k < G.nnz; k++) W.col[k] = (int32_t)G.row[k];
  double *pc = malloc(W.nnz * sizeof *pc), *P = malloc(W.nnz * sizeof *P), *beta = malloc(n * sizeof *beta);
  double *F = malloc(2 * n * sizeof *F);
  int *steps = malloc(n * sizeof *steps);
  double tc[REP], ts[REP], ta[REP];
  for (int r = -1; r < REP; r++) {
    double t0 = now();
    for (int64_t i = 0; i < n; i++) beta[i] = row_conditional_steps(&W, i, S.u, pc, &steps[i]);
    double t1 = now();
    for (int64_t i = 0; i < n; i++) row_symmetrize(&W, i, pc, P);
    double t2 = now();
    csr_t Pm = {n, W.nnz, W.rowptr, W.col, P};
    for (int64_t i = 0; i < n; i++) attr_row(&Pm, S.Y0, i, F);
    double t3 = now();
    if (r >= 0) { tc[r] = t1 - t0; ts[r] = t2 - t1; ta[r] = t3 - t2; }
  }
  qsort(tc, REP, sizeof(double), cmpd); qsort(ts, REP, sizeof(double), cmpd); qsort(ta, REP, sizeof(double), cmpd);
  int64_t nsearch = 0, tot_steps = 0, maxs = 0, exps = 0;
  for (int64_t i = 0; i < n; i++) {
    int64_t d = W.rowptr[i + 1] - W.rowptr[i];
    if (steps[i]) { nsearch++; tot_steps += steps[i]; if (steps[i] > maxs) maxs = steps[i]; exps += d * (steps[i] + 2); }
  }
  /* degrees */
  int64_t *deg = malloc(n * sizeof *deg);
  for (int64_t i = 0; i < n; i++) deg[i] = W.rowptr[i + 1] - W.rowptr[i];
  qsort(deg, n, sizeof *deg, cmpl);
  /* share of edges in rows of degree > 10 x mean */
  double mean = (double)W.nnz / n; int64_t heavy = 0;
  for (int64_t i = 0; i < n; i++) if (deg[i] > 10 * mean) heavy += deg[i];
  /* locality: median |i - j| over edges */
  int64_t sample = W.nnz < 2000000 ? W.nnz : 2000000, *dist = malloc(sample * sizeof *dist);
  for (int64_t s = 0; s < sample; s++) {
    int64_t k = (int64_t)((double)s / sample * W.nnz), i = 0, lo = 0, hi = n - 1;
    while (lo <= hi) { int64_t mid = (lo + hi) / 2; if (W.rowptr[mid] <= k) { i = mid; lo = mid + 1; } else hi = mid - 1; }
    dist[s] = llabs((int64_t)W.col[k] - i);
  }
  qsort(dist, sample, sizeof *dist, cmpl);
  const char *g = strrchr(argv[1], '/') ? strrchr(argv[1], '/') + 1 : argv[1];
  printf("graph,n,nnz,deg_min,deg_median,deg_p99,deg_max,heavy_edge_share,rows_searched,mean_steps,max_steps,exp_calls,"
         "cond_s,sym_s,attr_s,cond_ns_per_nnz,sym_ns_per_nnz,attr_ns_per_nnz,median_index_dist\n");
  printf("%s,%lld,%lld,%lld,%lld,%lld,%lld,%.4f,%lld,%.2f,%lld,%lld,%.6f,%.6f,%.6f,%.2f,%.2f,%.2f,%lld\n", g, (long long)n,
         (long long)W.nnz, (long long)deg[0], (long long)deg[n / 2], (long long)deg[(int64_t)(0.99 * n)], (long long)deg[n - 1],
         (double)heavy / W.nnz, (long long)nsearch, nsearch ? (double)tot_steps / nsearch : 0.0, (long long)maxs, (long long)exps,
         tc[REP / 2], ts[REP / 2], ta[REP / 2], 1e9 * tc[REP / 2] / W.nnz, 1e9 * ts[REP / 2] / W.nnz, 1e9 * ta[REP / 2] / W.nnz,
         (long long)dist[sample / 2]);
  return 0;
}

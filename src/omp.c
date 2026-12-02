/* omp.c -- OpenMP version.
 *
 * Irregular loops (rows of P and of the attraction, walk over points) use
 * schedule(runtime), set in par_init from -s/-c: static blocks, or dynamic
 * chunks of `chunk` iterations. Regular loops (codes, copies, gradient,
 * direct sum) use schedule(static). Z is an OpenMP reduction.
 * Small tree levels run sequentially (`if` clause): a parallel region
 * costs microseconds, more than the work of a few nodes.
 */
#include "kernels.h"
#include <omp.h>
#include <stdio.h>

const char *VERSION_NAME = "openmp";

/* Load-imbalance diagnostic (only if the environment has TSNE_BUSY=1): every
 * thread measures the time it spends inside the irregular loops (P rows,
 * attraction rows, walk); the loops use `nowait` so that the time of a thread
 * that finishes early is not hidden by the barrier. Printed at exit as
 * min / mean / max over threads, plus max/mean = the imbalance. */
static int BUSY = 0;
static double busy[3][256]; /* [loop][thread]; summed over repeats */
static const char *busy_name[3] = {"P-conditional", "attraction", "walk"};
#define BUSY_BEGIN double tb_ = BUSY ? omp_get_wtime() : 0
#define BUSY_END(L) if (BUSY) busy[L][omp_get_thread_num()] += omp_get_wtime() - tb_
#define PAR_MIN 1024 /* below this many items, loops over tree nodes run serially */

void par_init(int p, int sched, int chunk) {
  omp_set_num_threads(p);
  BUSY = getenv("TSNE_BUSY") && atoi(getenv("TSNE_BUSY")) && p <= 256;
  if (chunk <= 0) chunk = sched == SCHED_STATIC ? 0 : 64;
  omp_set_schedule(sched == SCHED_STATIC ? omp_sched_static : omp_sched_dynamic, chunk);
}
void par_finish(void) {
  if (!BUSY) return;
  const int p = omp_get_max_threads();
  for (int L = 0; L < 3; L++) {
    double mn = 1e300, mx = 0, sum = 0;
    for (int t = 0; t < p; t++) { mn = fmin(mn, busy[L][t]); mx = fmax(mx, busy[L][t]); sum += busy[L][t]; }
    fprintf(stderr, "busy %-14s per-thread s: min %.4f mean %.4f max %.4f  imbalance max/mean %.3f\n",
            busy_name[L], mn, sum / p, mx, mx / (sum / p));
  }
}

void compute_P(const csr_t *W, double u, double *pc, double *P, double *beta) {
  const int64_t n = W->n;
#pragma omp parallel
  {
    BUSY_BEGIN;
#pragma omp for schedule(runtime) nowait
    for (int64_t i = 0; i < n; i++) beta[i] = row_conditional(W, i, u, pc);
    BUSY_END(0);
#pragma omp barrier
    /* barrier: every p_{j|i} exists before anyone symmetrizes */
#pragma omp for schedule(runtime)
    for (int64_t i = 0; i < n; i++) row_symmetrize(W, i, pc, P);
  }
}

void attraction(const csr_t *Pm, const double *Y, double *F) {
#pragma omp parallel
  {
    BUSY_BEGIN;
#pragma omp for schedule(runtime) nowait
    for (int64_t i = 0; i < Pm->n; i++) attr_row(Pm, Y, i, F);
    BUSY_END(1);
  }
}

void tree_build(tree_t *T, const double *Y, int64_t n, int m) {
  T->n = n;
  T->m = m;
  double xmin = Y[0], xmax = Y[0], ymin = Y[1], ymax = Y[1];
#pragma omp parallel for schedule(static) reduction(min : xmin, ymin) reduction(max : xmax, ymax)
  for (int64_t i = 0; i < n; i++) {
    xmin = fmin(xmin, Y[2 * i]); xmax = fmax(xmax, Y[2 * i]);
    ymin = fmin(ymin, Y[2 * i + 1]); ymax = fmax(ymax, Y[2 * i + 1]);
  }
  tree_set_box(T, xmin, xmax, ymin, ymax);

  /* Morton codes and parallel LSD radix sort, in one parallel region.
   * Thread t owns block [n t / p, n (t+1) / p) in every pass. */
  const int p = omp_get_max_threads();
  int64_t *hist = malloc((size_t)p * RADIX_SIZE * sizeof *hist);
#pragma omp parallel
  {
    const int t = omp_get_thread_num(), nt = omp_get_num_threads();
    const int64_t lo = n * t / nt, hi = n * (t + 1) / nt;
    for (int64_t i = lo; i < hi; i++) {
      T->code[i] = point_code(T, Y[2 * i], Y[2 * i + 1]);
      T->perm[i] = (int32_t)i;
    }
    /* each thread keeps its own copy of the source/destination pointers
     * and swaps them after every pass, so no shared pointer is written */
    uint64_t *ks = T->code, *kd = T->code_tmp;
    int32_t *vs = T->perm, *vd = T->perm_tmp;
    for (int pass = 0; pass < RADIX_PASSES; pass++) {
      const int shift = pass * RADIX_BITS;
      radix_hist(ks, lo, hi, shift, &hist[(int64_t)t * RADIX_SIZE]);
#pragma omp barrier
#pragma omp single
      radix_offsets(hist, nt); /* implicit barrier at the end of single */
      radix_scatter(ks, vs, lo, hi, shift, &hist[(int64_t)t * RADIX_SIZE], kd, vd);
#pragma omp barrier
      uint64_t *tk = ks; ks = kd; kd = tk;
      int32_t *tv = vs; vs = vd; vd = tv;
    }
    /* RADIX_PASSES is even: the sorted data are back in T->code, T->perm */
#pragma omp for schedule(static)
    for (int64_t k = 0; k < n; k++) {
      T->Ys[2 * k] = Y[2 * T->perm[k]];
      T->Ys[2 * k + 1] = Y[2 * T->perm[k] + 1];
    }
  }
  free(hist);

  tree_reserve(T, 1, 1);
  T->node[0] = (node_t){0, 0, 0, (int32_t)n, -1, 0, 0};
  T->lvl_start[0] = 0;
  T->lvl_start[1] = 1;
  T->nnodes = 1;
  int l = 0;
  while (T->lvl_start[l + 1] > T->lvl_start[l]) {
    const int64_t a = T->lvl_start[l], b = T->lvl_start[l + 1], nl = b - a;
    tree_reserve(T, T->nnodes, nl);
#pragma omp parallel for schedule(static) if (nl >= PAR_MIN)
    for (int64_t v = a; v < b; v++)
      T->node[v].nchild = (int8_t)node_split(T, &T->node[v], &T->split[5 * (v - a)]);
    int64_t off = b; /* sequential scan: nl is at most a few 10^4 */
    for (int64_t v = a; v < b; v++) { T->choff[v - a] = off; off += T->node[v].nchild; }
    tree_reserve(T, off, nl);
#pragma omp parallel for schedule(static) if (nl >= PAR_MIN)
    for (int64_t v = a; v < b; v++) node_fill(T, v, &T->split[5 * (v - a)], T->choff[v - a]);
    T->nnodes = off;
    l++;
    T->lvl_start[l + 1] = off;
  }
  T->nlevels = l;
}

void tree_com(tree_t *T) {
  for (int l = T->nlevels - 1; l >= 0; l--) {
    const int64_t a = T->lvl_start[l], b = T->lvl_start[l + 1];
#pragma omp parallel for schedule(static) if (b - a >= PAR_MIN)
    for (int64_t v = a; v < b; v++) node_com(T, v);
  }
}

double bh_repulsion(const tree_t *T, double theta, double *Frep, int64_t *stats) {
  const double theta2 = theta * theta;
  const int64_t n = T->n;
  double Z = 0.0;
#pragma omp parallel
  {
    BUSY_BEGIN;
#pragma omp for schedule(runtime) reduction(+ : Z) nowait
    for (int64_t k = 0; k < n; k++) {
      double rx, ry;
      const int32_t i = T->perm[k];
      Z += walk_point(T, k, theta2, &rx, &ry, stats ? &stats[2 * i] : NULL);
      Frep[2 * i] = rx;
      Frep[2 * i + 1] = ry;
    }
    BUSY_END(2);
#pragma omp barrier
    /* barrier: with nowait, the reduction into Z is complete only after it */
    const double iz = 1.0 / Z;
#pragma omp for schedule(static)
    for (int64_t i = 0; i < 2 * n; i++) Frep[i] *= iz;
  }
  return Z;
}

double direct_repulsion(const double *Y, int64_t n, double *Frep) {
  double Z = 0.0;
#pragma omp parallel
  {
#pragma omp for schedule(static) reduction(+ : Z)
    for (int64_t i = 0; i < n; i++) Z += direct_point(Y, n, i, &Frep[2 * i], &Frep[2 * i + 1]);
    const double iz = 1.0 / Z;
#pragma omp for schedule(static)
    for (int64_t i = 0; i < 2 * n; i++) Frep[i] *= iz;
  }
  return Z;
}

void gradient(const double *Fa, const double *Fr, int64_t n, double *g) {
#pragma omp parallel for schedule(static)
  for (int64_t i = 0; i < 2 * n; i++) g[i] = 4.0 * (Fa[i] - Fr[i]);
}

/* cilk.c -- OpenCilk version.
 *
 * Loops are cilk_for: the range is split recursively in halves down to a
 * grain size, and idle workers steal halves from busy ones (work stealing).
 * That balances irregular loops (rows of very different degree, walks of
 * different length) without a schedule choice; -s/-c are ignored.
 * Z is a reducer: every strand that runs in parallel gets its own view
 * (initialized by zero_d), and views are merged with add_d when strands
 * join, so there is no race and no lock. Min/max of the bounding box and
 * the radix-sort histograms use explicit blocks, one per worker.
 * The number of workers comes from CILK_NWORKERS, set in par_init before
 * the runtime starts.
 */
#include "kernels.h"
#include <cilk/cilk.h>
#include <cilk/cilk_api.h>
#include <stdio.h>
#include <string.h>
#include <unistd.h>

const char *VERSION_NAME = "opencilk";
#define PAR_MIN 1024

static int NB = 1; /* blocks for the bounding box and the radix sort */

/* The OpenCilk runtime reads CILK_NWORKERS once, when the program starts
 * (before main), so setting it here would be too late (bug found in
 * testing: p = 1 and p = 3 both ran with 2 workers). If the variable does
 * not already say p, set it and restart this same program with the same
 * arguments; the restarted process finds it set and continues. main()
 * calls par_init before reading any file, so nothing is wasted. */
void par_init(int p, int sched, int chunk) {
  char s[16];
  snprintf(s, sizeof s, "%d", p);
  const char *cur = getenv("CILK_NWORKERS");
  if (!cur || strcmp(cur, s) != 0) {
    setenv("CILK_NWORKERS", s, 1);
    execv("/proc/self/exe", MAIN_ARGV);
    perror("execv"); /* only reached if the restart failed */
  }
  NB = p;
}
void par_finish(void) {
  if ((int)__cilkrts_get_nworkers() != NB) /* CILK_NWORKERS was read too early */
    fprintf(stderr, "warning: %d Cilk workers, %d requested\n", __cilkrts_get_nworkers(), NB);
}

static void zero_d(void *v) { *(double *)v = 0.0; }
static void add_d(void *l, void *r) { *(double *)l += *(double *)r; }

void compute_P(const csr_t *W, double u, double *pc, double *P, double *beta) {
  cilk_for (int64_t i = 0; i < W->n; i++) beta[i] = row_conditional(W, i, u, pc);
  /* a cilk_for ends with an implicit sync: all p_{j|i} exist */
  cilk_for (int64_t i = 0; i < W->n; i++) row_symmetrize(W, i, pc, P);
}

void attraction(const csr_t *Pm, const double *Y, double *F) {
  cilk_for (int64_t i = 0; i < Pm->n; i++) attr_row(Pm, Y, i, F);
}

void tree_build(tree_t *T, const double *Y, int64_t n, int m) {
  T->n = n;
  T->m = m;
  const int B = NB;
  double *mm = malloc(4 * B * sizeof *mm);
  cilk_for (int b = 0; b < B; b++) {
    const int64_t lo = n * b / B, hi = n * (b + 1) / B;
    double xmin = INFINITY, xmax = -INFINITY, ymin = INFINITY, ymax = -INFINITY;
    for (int64_t i = lo; i < hi; i++) {
      xmin = fmin(xmin, Y[2 * i]); xmax = fmax(xmax, Y[2 * i]);
      ymin = fmin(ymin, Y[2 * i + 1]); ymax = fmax(ymax, Y[2 * i + 1]);
    }
    mm[4 * b] = xmin; mm[4 * b + 1] = xmax; mm[4 * b + 2] = ymin; mm[4 * b + 3] = ymax;
  }
  double xmin = mm[0], xmax = mm[1], ymin = mm[2], ymax = mm[3];
  for (int b = 1; b < B; b++) {
    xmin = fmin(xmin, mm[4 * b]); xmax = fmax(xmax, mm[4 * b + 1]);
    ymin = fmin(ymin, mm[4 * b + 2]); ymax = fmax(ymax, mm[4 * b + 3]);
  }
  free(mm);
  tree_set_box(T, xmin, xmax, ymin, ymax);

  cilk_for (int64_t i = 0; i < n; i++) {
    T->code[i] = point_code(T, Y[2 * i], Y[2 * i + 1]);
    T->perm[i] = (int32_t)i;
  }
  /* radix sort: B blocks; histogram (parallel) -> offsets (serial) ->
   * scatter (parallel), each phase separated by the sync of cilk_for */
  int64_t *hist = malloc((size_t)B * RADIX_SIZE * sizeof *hist);
  for (int pass = 0; pass < RADIX_PASSES; pass++) {
    const int shift = pass * RADIX_BITS;
    cilk_for (int b = 0; b < B; b++)
      radix_hist(T->code, n * b / B, n * (b + 1) / B, shift, &hist[(int64_t)b * RADIX_SIZE]);
    radix_offsets(hist, B);
    cilk_for (int b = 0; b < B; b++)
      radix_scatter(T->code, T->perm, n * b / B, n * (b + 1) / B, shift, &hist[(int64_t)b * RADIX_SIZE],
                    T->code_tmp, T->perm_tmp);
    uint64_t *tk = T->code; T->code = T->code_tmp; T->code_tmp = tk;
    int32_t *tv = T->perm; T->perm = T->perm_tmp; T->perm_tmp = tv;
  }
  free(hist);
  cilk_for (int64_t k = 0; k < n; k++) {
    T->Ys[2 * k] = Y[2 * T->perm[k]];
    T->Ys[2 * k + 1] = Y[2 * T->perm[k] + 1];
  }

  tree_reserve(T, 1, 1);
  T->node[0] = (node_t){0, 0, 0, (int32_t)n, -1, 0, 0};
  T->lvl_start[0] = 0;
  T->lvl_start[1] = 1;
  T->nnodes = 1;
  int l = 0;
  while (T->lvl_start[l + 1] > T->lvl_start[l]) {
    const int64_t a = T->lvl_start[l], b = T->lvl_start[l + 1], nl = b - a;
    tree_reserve(T, T->nnodes, nl);
    if (nl >= PAR_MIN) {
      cilk_for (int64_t v = a; v < b; v++)
        T->node[v].nchild = (int8_t)node_split(T, &T->node[v], &T->split[5 * (v - a)]);
    } else {
      for (int64_t v = a; v < b; v++)
        T->node[v].nchild = (int8_t)node_split(T, &T->node[v], &T->split[5 * (v - a)]);
    }
    int64_t off = b;
    for (int64_t v = a; v < b; v++) { T->choff[v - a] = off; off += T->node[v].nchild; }
    tree_reserve(T, off, nl);
    if (nl >= PAR_MIN) {
      cilk_for (int64_t v = a; v < b; v++) node_fill(T, v, &T->split[5 * (v - a)], T->choff[v - a]);
    } else {
      for (int64_t v = a; v < b; v++) node_fill(T, v, &T->split[5 * (v - a)], T->choff[v - a]);
    }
    T->nnodes = off;
    l++;
    T->lvl_start[l + 1] = off;
  }
  T->nlevels = l;
}

void tree_com(tree_t *T) {
  for (int l = T->nlevels - 1; l >= 0; l--) {
    const int64_t a = T->lvl_start[l], b = T->lvl_start[l + 1];
    if (b - a >= PAR_MIN) {
      cilk_for (int64_t v = a; v < b; v++) node_com(T, v);
    } else {
      for (int64_t v = a; v < b; v++) node_com(T, v);
    }
  }
}

double bh_repulsion(const tree_t *T, double theta, double *Frep, int64_t *stats) {
  const double theta2 = theta * theta;
  double cilk_reducer(zero_d, add_d) Z = 0.0;
  cilk_for (int64_t k = 0; k < T->n; k++) {
    double rx, ry;
    const int32_t i = T->perm[k];
    Z += walk_point(T, k, theta2, &rx, &ry, stats ? &stats[2 * i] : NULL);
    Frep[2 * i] = rx;
    Frep[2 * i + 1] = ry;
  }
  const double z = Z, iz = 1.0 / z;
  cilk_for (int64_t i = 0; i < 2 * T->n; i++) Frep[i] *= iz;
  return z;
}

double direct_repulsion(const double *Y, int64_t n, double *Frep) {
  double cilk_reducer(zero_d, add_d) Z = 0.0;
  cilk_for (int64_t i = 0; i < n; i++) Z += direct_point(Y, n, i, &Frep[2 * i], &Frep[2 * i + 1]);
  const double z = Z, iz = 1.0 / z;
  cilk_for (int64_t i = 0; i < 2 * n; i++) Frep[i] *= iz;
  return z;
}

void gradient(const double *Fa, const double *Fr, int64_t n, double *g) {
  cilk_for (int64_t i = 0; i < 2 * n; i++) g[i] = 4.0 * (Fa[i] - Fr[i]);
}

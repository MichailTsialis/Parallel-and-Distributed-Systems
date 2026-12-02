/* seq.c -- the sequential version: the reference for the parallel ones. */
#include "kernels.h"

const char *VERSION_NAME = "seq";
void par_init(int p, int sched, int chunk) { (void)p; (void)sched; (void)chunk; }
void par_finish(void) {}

void compute_P(const csr_t *W, double u, double *pc, double *P, double *beta) {
  for (int64_t i = 0; i < W->n; i++) beta[i] = row_conditional(W, i, u, pc);
  for (int64_t i = 0; i < W->n; i++) row_symmetrize(W, i, pc, P);
}

void attraction(const csr_t *Pm, const double *Y, double *F) {
  for (int64_t i = 0; i < Pm->n; i++) attr_row(Pm, Y, i, F);
}

void tree_build(tree_t *T, const double *Y, int64_t n, int m) {
  T->n = n;
  T->m = m;
  /* bounding box */
  double xmin = Y[0], xmax = Y[0], ymin = Y[1], ymax = Y[1];
  for (int64_t i = 1; i < n; i++) {
    xmin = fmin(xmin, Y[2 * i]); xmax = fmax(xmax, Y[2 * i]);
    ymin = fmin(ymin, Y[2 * i + 1]); ymax = fmax(ymax, Y[2 * i + 1]);
  }
  tree_set_box(T, xmin, xmax, ymin, ymax);
  /* Morton codes */
  for (int64_t i = 0; i < n; i++) {
    T->code[i] = point_code(T, Y[2 * i], Y[2 * i + 1]);
    T->perm[i] = (int32_t)i;
  }
  /* radix sort, one block */
  int64_t hist[RADIX_SIZE];
  for (int pass = 0; pass < RADIX_PASSES; pass++) {
    const int shift = pass * RADIX_BITS;
    radix_hist(T->code, 0, n, shift, hist);
    radix_offsets(hist, 1);
    radix_scatter(T->code, T->perm, 0, n, shift, hist, T->code_tmp, T->perm_tmp);
    uint64_t *tk = T->code; T->code = T->code_tmp; T->code_tmp = tk;
    int32_t *tv = T->perm; T->perm = T->perm_tmp; T->perm_tmp = tv;
  }
  /* points in sorted order */
  for (int64_t k = 0; k < n; k++) {
    T->Ys[2 * k] = Y[2 * T->perm[k]];
    T->Ys[2 * k + 1] = Y[2 * T->perm[k] + 1];
  }
  /* level-by-level node creation */
  tree_reserve(T, 1, 1);
  T->node[0] = (node_t){0, 0, 0, (int32_t)n, -1, 0, 0};
  T->lvl_start[0] = 0;
  T->lvl_start[1] = 1;
  T->nnodes = 1;
  int l = 0;
  while (T->lvl_start[l + 1] > T->lvl_start[l]) {
    const int64_t a = T->lvl_start[l], b = T->lvl_start[l + 1], nl = b - a;
    tree_reserve(T, T->nnodes, nl);
    for (int64_t v = a; v < b; v++)  /* pass 1: split points, child counts */
      T->node[v].nchild = (int8_t)node_split(T, &T->node[v], &T->split[5 * (v - a)]);
    int64_t off = b;                 /* prefix sum: where children go */
    for (int64_t v = a; v < b; v++) { T->choff[v - a] = off; off += T->node[v].nchild; }
    tree_reserve(T, off, nl);
    for (int64_t v = a; v < b; v++)  /* pass 2: write children */
      node_fill(T, v, &T->split[5 * (v - a)], T->choff[v - a]);
    T->nnodes = off;
    l++;
    T->lvl_start[l + 1] = off;
  }
  T->nlevels = l; /* levels 0 .. l-1 are non-empty */
}

void tree_com(tree_t *T) {
  for (int l = T->nlevels - 1; l >= 0; l--)
    for (int64_t v = T->lvl_start[l]; v < T->lvl_start[l + 1]; v++) node_com(T, v);
}

double bh_repulsion(const tree_t *T, double theta, double *Frep, int64_t *stats) {
  const double theta2 = theta * theta;
  double Z = 0.0;
  for (int64_t k = 0; k < T->n; k++) {
    double rx, ry;
    const int32_t i = T->perm[k];
    Z += walk_point(T, k, theta2, &rx, &ry, stats ? &stats[2 * i] : NULL);
    Frep[2 * i] = rx;
    Frep[2 * i + 1] = ry;
  }
  const double iz = 1.0 / Z;
  for (int64_t i = 0; i < 2 * T->n; i++) Frep[i] *= iz;
  return Z;
}

double direct_repulsion(const double *Y, int64_t n, double *Frep) {
  double Z = 0.0;
  for (int64_t i = 0; i < n; i++) Z += direct_point(Y, n, i, &Frep[2 * i], &Frep[2 * i + 1]);
  const double iz = 1.0 / Z;
  for (int64_t i = 0; i < 2 * n; i++) Frep[i] *= iz;
  return Z;
}

void gradient(const double *Fa, const double *Fr, int64_t n, double *g) {
  for (int64_t i = 0; i < 2 * n; i++) g[i] = 4.0 * (Fa[i] - Fr[i]);
}

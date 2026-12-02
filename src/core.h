/* core.h -- data structures and the per-item kernels of the t-SNE gradient.
 *
 * Everything here is SEQUENTIAL work on one item (one row, one point, one
 * tree node, one block of keys). The four versions (seq.c, omp.c, pth.c,
 * cilk.c) differ only in HOW they distribute these items over threads, so
 * all four compute exactly the same thing; only the order of summation in
 * reductions (Z, the radix-sort scan is exact) can change the last digits.
 *
 * Notation follows README.md: W adjacency, P joint probabilities, Y the 2 x n
 * embedding stored point by point (y_i = (Y[2i], Y[2i+1])).
 */
#ifndef CORE_H
#define CORE_H

#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

/* ------------------------------------------------------------------ */
/* Sparse matrix: compressed sparse row. W is symmetric, so the CSC     */
/* arrays of the .mat file are also its CSR arrays. 32-bit column       */
/* indices halve the index traffic of the sparse product.               */
/* ------------------------------------------------------------------ */
typedef struct {
  int64_t n, nnz;
  int64_t *rowptr; /* n + 1 */
  int32_t *col;    /* nnz, sorted within each row */
  double *val;     /* nnz */
} csr_t;

/* ------------------------------------------------------------------ */
/* Step 1: conditional probabilities of one row, by bisection on beta.  */
/* ------------------------------------------------------------------ */
#define PERP_TOL 1e-5   /* |H_i - log min(u, d_i)| < PERP_TOL (README) */
#define PERP_MAXSTEPS 200

/* Writes p_{j|i} for the d_i entries of row i into pc[rowptr[i] ..], and
 * returns beta_i (0 for a uniform row, as in the reference files).
 *
 * p_{j|i} = x_j^beta / sum_k x_k^beta with x_j = w_ij / max_k w_ik <= 1
 * (same ratio as with w, no overflow). With l_j = log x_j <= 0:
 *   S(beta) = sum_j exp(beta l_j),   p_j = exp(beta l_j) / S,
 *   H(beta) = -sum_j p_j log p_j = log S - beta * sum_j p_j l_j.
 * H decreases from log d_i (beta = 0) as beta grows, so bisection works:
 * start at beta = 1; while no upper bound is known, double beta. */
/* steps (may be NULL): receives the number of bisection steps (0 if uniform) */
static inline double row_conditional_steps(const csr_t *W, int64_t i, double u,
                                           double *pc, int *steps) {
  const int64_t a = W->rowptr[i], b = W->rowptr[i + 1];
  const int64_t d = b - a;
  if (steps) *steps = 0;
  if (d == 0) return 0.0;
  double wmax = W->val[a], wmin = W->val[a];
  for (int64_t k = a + 1; k < b; k++) {
    if (W->val[k] > wmax) wmax = W->val[k];
    if (W->val[k] < wmin) wmin = W->val[k];
  }
  if (u >= (double)d || wmax == wmin) { /* uniform row: p = 1/d, beta = 0 */
    for (int64_t k = a; k < b; k++) pc[k] = 1.0 / (double)d;
    return 0.0;
  }
  const double target = log(u); /* u < d here, so min(u, d) = u */
  /* keep l_j in pc[] during the search; overwritten by p_j at the end */
  for (int64_t k = a; k < b; k++) pc[k] = log(W->val[k] / wmax);

  double beta = 1.0, lo = 0.0, hi = INFINITY, S = 0.0;
  int step;
  for (step = 0; step < PERP_MAXSTEPS; step++) {
    double E = 0.0;
    S = 0.0;
    for (int64_t k = a; k < b; k++) {
      double e = exp(beta * pc[k]);
      S += e;
      E += e * pc[k];
    }
    double H = log(S) - beta * E / S;
    double diff = H - target;
    if (fabs(diff) < PERP_TOL) break;
    if (diff > 0) { /* entropy too high: sharpen, beta up */
      lo = beta;
      beta = isinf(hi) ? 2.0 * beta : 0.5 * (lo + hi);
    } else {        /* entropy too low: beta down */
      hi = beta;
      beta = 0.5 * (lo + hi);
    }
  }
  if (steps) *steps = step + 1;
  S = 0.0;
  for (int64_t k = a; k < b; k++) S += exp(beta * pc[k]);
  for (int64_t k = a; k < b; k++) pc[k] = exp(beta * pc[k]) / S;
  return beta;
}
static inline double row_conditional(const csr_t *W, int64_t i, double u, double *pc) {
  return row_conditional_steps(W, i, u, pc, NULL);
}

/* Position of entry (j, i) in row j: binary search (rows are sorted).
 * W is symmetric, so it always exists. This is the "transpose lookup"
 * that gives p_{i|j} for the entry (i, j). */
static inline int64_t find_entry(const csr_t *W, int64_t j, int32_t i) {
  int64_t lo = W->rowptr[j], hi = W->rowptr[j + 1] - 1;
  while (lo <= hi) {
    int64_t mid = (lo + hi) >> 1;
    int32_t c = W->col[mid];
    if (c == i) return mid;
    if (c < i) lo = mid + 1; else hi = mid - 1;
  }
  return -1;
}

/* p_ij = (p_{j|i} + p_{i|j}) / (2n) for the entries of row i. */
static inline void row_symmetrize(const csr_t *W, int64_t i, const double *pc,
                                  double *P) {
  const double s = 1.0 / (2.0 * (double)W->n);
  for (int64_t k = W->rowptr[i]; k < W->rowptr[i + 1]; k++) {
    int64_t t = find_entry(W, W->col[k], (int32_t)i);
    P[k] = (pc[k] + pc[t]) * s;
  }
}

/* ------------------------------------------------------------------ */
/* Step 2: attraction, one row of (D - A) Y^T with                      */
/* A_ij = p_ij / (1 + d_ij^2) computed on the fly:                       */
/*   F_i = sum_j A_ij (y_i - y_j) = (sum_j A_ij) y_i - sum_j A_ij y_j.   */
/* Cost: O(d_i), two reads per edge (col index, P value) plus the       */
/* indirect read of y_j.                                                 */
/* ------------------------------------------------------------------ */
static inline void attr_row(const csr_t *P, const double *Y, int64_t i,
                            double *F) {
  const double xi = Y[2 * i], yi = Y[2 * i + 1];
  double fx = 0.0, fy = 0.0;
  for (int64_t k = P->rowptr[i]; k < P->rowptr[i + 1]; k++) {
    const int64_t j = P->col[k];
    const double dx = xi - Y[2 * j], dy = yi - Y[2 * j + 1];
    const double a = P->val[k] / (1.0 + dx * dx + dy * dy);
    fx += a * dx;
    fy += a * dy;
  }
  F[2 * i] = fx;
  F[2 * i + 1] = fy;
}

/* ------------------------------------------------------------------ */
/* Step 3: adaptive quadtree built from Morton (Z-order) codes.         */
/*                                                                      */
/* 1. bounding square [x0, x0+side) x [y0, y0+side) of all points;      */
/* 2. each point gets a cell index (qx, qy) on a 2^D x 2^D grid, and    */
/*    its Morton code interleaves the bits of qx and qy, so the 2 bits  */
/*    at position 2(D-1-l) say which quadrant it lies in at level l+1;  */
/* 3. sort points by code (radix sort): every cell of every level is    */
/*    now a CONTIGUOUS range of the sorted points;                      */
/* 4. build the tree level by level: a node of level l holding more     */
/*    than m points (leaf capacity) is split into its non-empty         */
/*    quadrants by 3 binary searches in its range; children of a node  */
/*    are stored contiguously. Each level is one parallel loop over its */
/*    nodes plus a prefix sum of child counts (where children go).      */
/* The tree is adaptive (a cell is split only while it has > m points)  */
/* but every split is the geometric quadrant split, as in a quadtree.   */
/* ------------------------------------------------------------------ */
#define QT_MAXD 21 /* levels below the root; Morton code uses 2*21 bits */

typedef struct {
  double cx, cy;      /* center of mass (filled by the COM pass) */
  int32_t start;      /* points [start, start + count) in sorted order */
  int32_t count;      /* N_cell */
  int32_t child;      /* index of first child, -1 for a leaf */
  int8_t nchild;      /* number of (non-empty) children, 0 for a leaf */
  int8_t level;       /* 0 = root */
} node_t;             /* 32 bytes: two nodes per cache line */

typedef struct {
  int64_t n;
  int m;                   /* leaf capacity */
  double x0, y0, side;     /* bounding square */
  double diag2[QT_MAXD + 1]; /* squared diagonal of a cell of level l */
  uint64_t *code, *code_tmp; /* Morton codes, sorted (and scratch) */
  int32_t *perm, *perm_tmp;  /* sorted position -> original point index */
  double *Ys;                /* points in sorted order, interleaved x,y */
  node_t *node;              /* all nodes, level by level */
  int64_t nnodes, cap;
  int64_t lvl_start[QT_MAXD + 2]; /* nodes of level l: [lvl_start[l], lvl_start[l+1]) */
  int nlevels;
  /* scratch for the level-by-level build */
  int32_t *split;   /* 5 boundaries per node of the current level */
  int64_t *choff;   /* child offset per node of the current level */
  int64_t scap;
} tree_t;

/* Simple, obviously-correct 2D interleave (bit b of qx -> bit 2b+1,
 * bit b of qy -> bit 2b). Kept as a loop: the build is not the bottleneck
 * and this is easy to explain. */
static inline uint64_t morton2(uint32_t qx, uint32_t qy) {
  uint64_t c = 0;
  for (int b = QT_MAXD - 1; b >= 0; b--)
    c = (c << 2) | ((uint64_t)((qx >> b) & 1u) << 1) | ((qy >> b) & 1u);
  return c;
}

/* Morton code of point (x, y) inside the bounding square. */
static inline uint64_t point_code(const tree_t *T, double x, double y) {
  const double scale = (double)(1u << QT_MAXD) / T->side;
  int64_t qx = (int64_t)((x - T->x0) * scale);
  int64_t qy = (int64_t)((y - T->y0) * scale);
  const int64_t qmax = (1 << QT_MAXD) - 1;
  qx = qx < 0 ? 0 : (qx > qmax ? qmax : qx);
  qy = qy < 0 ? 0 : (qy > qmax ? qmax : qy);
  return morton2((uint32_t)qx, (uint32_t)qy);
}

/* Set the bounding square from the coordinate extremes (with a small
 * margin so that the maximum point falls strictly inside), and the
 * squared cell diagonal of every level: diag = sqrt(2) * side / 2^l. */
static inline void tree_set_box(tree_t *T, double xmin, double xmax,
                                double ymin, double ymax) {
  double side = fmax(xmax - xmin, ymax - ymin);
  if (side <= 0) side = 1.0;
  side *= 1.0 + 1e-9;
  T->x0 = xmin; T->y0 = ymin; T->side = side;
  for (int l = 0; l <= QT_MAXD; l++) {
    double s = side / (double)(1ull << l);
    T->diag2[l] = 2.0 * s * s;
  }
}

/* ---- LSD radix sort of (code, perm) pairs: 4 passes of 11 bits ----- */
#define RADIX_BITS 11
#define RADIX_SIZE (1 << RADIX_BITS)
#define RADIX_PASSES 4 /* 44 bits >= 42 bits of the code */

/* histogram of digit (code >> shift) & mask over keys [lo, hi) */
static inline void radix_hist(const uint64_t *key, int64_t lo, int64_t hi,
                              int shift, int64_t *hist) {
  memset(hist, 0, RADIX_SIZE * sizeof *hist);
  for (int64_t k = lo; k < hi; k++) hist[(key[k] >> shift) & (RADIX_SIZE - 1)]++;
}
/* Turn per-block histograms hist[b][digit] into start offsets: all
 * blocks' digit 0 first (block 0, then 1, ...), then digit 1, ... This
 * keeps the sort stable, which LSD radix sort needs. Sequential:
 * B * 2048 additions. */
static inline void radix_offsets(int64_t *hist, int B) {
  int64_t s = 0;
  for (int d = 0; d < RADIX_SIZE; d++)
    for (int b = 0; b < B; b++) {
      int64_t c = hist[(int64_t)b * RADIX_SIZE + d];
      hist[(int64_t)b * RADIX_SIZE + d] = s;
      s += c;
    }
}
/* scatter keys [lo, hi) to their places, using (and advancing) offs */
static inline void radix_scatter(const uint64_t *key, const int32_t *val,
                                 int64_t lo, int64_t hi, int shift,
                                 int64_t *offs, uint64_t *key_out,
                                 int32_t *val_out) {
  for (int64_t k = lo; k < hi; k++) {
    int64_t t = offs[(key[k] >> shift) & (RADIX_SIZE - 1)]++;
    key_out[t] = key[k];
    val_out[t] = val[k];
  }
}

/* ---- level-by-level build -------------------------------------------- */
/* first index in [lo, hi) of the sorted codes whose 2-bit digit at
 * `shift` is >= q (codes in a node's range share all higher digits, so
 * the digit is monotone in the range) */
static inline int64_t lower_digit(const uint64_t *code, int64_t lo, int64_t hi,
                                  int shift, uint64_t q) {
  while (lo < hi) {
    int64_t mid = (lo + hi) >> 1;
    if (((code[mid] >> shift) & 3u) < q) lo = mid + 1; else hi = mid;
  }
  return lo;
}

/* Pass 1 for node v of level l: decide leaf or split; if split, store the
 * 5 quadrant boundaries in sp[0..4] and return the number of non-empty
 * quadrants. */
static inline int node_split(const tree_t *T, const node_t *v, int32_t *sp) {
  const int l = v->level;
  if (v->count <= T->m || l >= QT_MAXD) return 0; /* leaf */
  const int shift = 2 * (QT_MAXD - 1 - l);
  const int64_t a = v->start, b = (int64_t)v->start + v->count;
  sp[0] = (int32_t)a;
  for (uint64_t q = 1; q < 4; q++)
    sp[q] = (int32_t)lower_digit(T->code, sp[q - 1], b, shift, q);
  sp[4] = (int32_t)b;
  int nc = 0;
  for (int q = 0; q < 4; q++) nc += sp[q + 1] > sp[q];
  return nc;
}
/* Pass 2: write the children of node v at node[off ...]. */
static inline void node_fill(tree_t *T, int64_t vi, const int32_t *sp,
                             int64_t off) {
  node_t *v = &T->node[vi];
  if (v->nchild == 0) { v->child = -1; return; }
  v->child = (int32_t)off;
  for (int q = 0; q < 4; q++) {
    if (sp[q + 1] == sp[q]) continue;
    node_t *c = &T->node[off++];
    c->start = sp[q];
    c->count = sp[q + 1] - sp[q];
    c->level = (int8_t)(v->level + 1);
    c->child = -1;
    c->nchild = 0;
  }
}

/* make room for `need` nodes in total and for `lvl` scratch entries */
static inline void tree_reserve(tree_t *T, int64_t need, int64_t lvl) {
  if (need > T->cap) {
    int64_t c = T->cap ? T->cap : 1024;
    while (c < need) c *= 2;
    T->node = realloc(T->node, c * sizeof *T->node);
    T->cap = c;
  }
  if (lvl > T->scap) {
    int64_t c = T->scap ? T->scap : 1024;
    while (c < lvl) c *= 2;
    T->split = realloc(T->split, 5 * c * sizeof *T->split);
    T->choff = realloc(T->choff, c * sizeof *T->choff);
    T->scap = c;
  }
}

/* ---- centers of mass, bottom-up --------------------------------------- */
static inline void node_com(tree_t *T, int64_t vi) {
  node_t *v = &T->node[vi];
  double sx = 0.0, sy = 0.0;
  if (v->nchild == 0) { /* leaf: mean of its points */
    for (int64_t k = v->start; k < (int64_t)v->start + v->count; k++) {
      sx += T->Ys[2 * k];
      sy += T->Ys[2 * k + 1];
    }
  } else { /* internal: children's centers weighted by their counts */
    for (int c = v->child; c < v->child + v->nchild; c++) {
      sx += T->node[c].count * T->node[c].cx;
      sy += T->node[c].count * T->node[c].cy;
    }
  }
  v->cx = sx / v->count;
  v->cy = sy / v->count;
}

/* ------------------------------------------------------------------ */
/* Barnes-Hut walk for the point at sorted position k.                  */
/* Adds to (*rx, *ry) the UNNORMALIZED repulsion                         */
/*   sum_j (1 + d_ij^2)^-2 (y_i - y_j)                                   */
/* and returns this point's part of Z, sum_j (1 + d_ij^2)^-1.            */
/* A cell is accepted as one body when r_cell / |y_i - y_cell| < theta,  */
/* with r_cell the cell DIAGONAL; tested as r^2 < theta^2 d^2 (no sqrt). */
/* If y_i lies in the cell, |y_i - y_cell| <= r_cell, so for theta < 1   */
/* a cell containing y_i is never accepted: self-interaction is avoided  */
/* by skipping j = k at the leaves only.                                 */
/* If stats is not NULL, stats[0] += cells visited, stats[1] += points   */
/* added one by one at leaves.                                           */
/* ------------------------------------------------------------------ */
#define WALK_STACK 128 /* >= 3 * QT_MAXD + 1 */

static inline double walk_point(const tree_t *T, int64_t k, double theta2,
                                double *rx, double *ry, int64_t *stats) {
  const double xi = T->Ys[2 * k], yi = T->Ys[2 * k + 1];
  double z = 0.0, fx = 0.0, fy = 0.0;
  int64_t cells = 0, pts = 0;
  int32_t stack[WALK_STACK];
  int sp = 0;
  stack[sp++] = 0; /* root */
  while (sp > 0) {
    const node_t *c = &T->node[stack[--sp]];
    cells++;
    const double dx = xi - c->cx, dy = yi - c->cy;
    const double d2 = dx * dx + dy * dy;
    if (T->diag2[c->level] < theta2 * d2) {
      /* far enough: the whole cell acts as N_cell points at its center */
      const double q = 1.0 / (1.0 + d2);
      const double nq = c->count * q;
      z += nq;
      fx += nq * q * dx;
      fy += nq * q * dy;
    } else if (c->nchild == 0) {
      /* leaf: add its points one by one, except y_i itself */
      const int64_t a = c->start, b = (int64_t)c->start + c->count;
      pts += b - a;
      for (int64_t j = a; j < b; j++) {
        if (j == k) continue;
        const double ex = xi - T->Ys[2 * j], ey = yi - T->Ys[2 * j + 1];
        const double q = 1.0 / (1.0 + ex * ex + ey * ey);
        z += q;
        fx += q * q * ex;
        fy += q * q * ey;
      }
    } else {
      for (int ch = c->child; ch < c->child + c->nchild; ch++) stack[sp++] = ch;
    }
  }
  *rx = fx;
  *ry = fy;
  if (stats) { stats[0] += cells; stats[1] += pts; }
  return z;
}

/* ------------------------------------------------------------------ */
/* Direct O(n^2) repulsion for point i.                                 */
/* The loop runs over ALL j, including j = i: there d = 0, so the term  */
/* adds exactly 1 to z and 0 to the force; we subtract the 1 afterwards. */
/* Without the branch the loop vectorizes.                               */
/* ------------------------------------------------------------------ */
static inline double direct_point(const double *Y, int64_t n, int64_t i,
                                  double *rx, double *ry) {
  const double xi = Y[2 * i], yi = Y[2 * i + 1];
  double z = 0.0, fx = 0.0, fy = 0.0;
  for (int64_t j = 0; j < n; j++) {
    const double dx = xi - Y[2 * j], dy = yi - Y[2 * j + 1];
    const double q = 1.0 / (1.0 + dx * dx + dy * dy);
    z += q;
    fx += q * q * dx;
    fy += q * q * dy;
  }
  *rx = fx;
  *ry = fy;
  return z - 1.0;
}

#endif

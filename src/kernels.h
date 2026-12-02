/* kernels.h -- the phases of the gradient. Each of seq.c, omp.c, pth.c,
 * cilk.c implements this interface; the driver (main.c) is shared. */
#ifndef KERNELS_H
#define KERNELS_H
#include "core.h"

/* scheduling of the irregular loops (rows of P / attraction, walk):
 *   SCHED_STATIC  equal blocks of iterations per thread
 *   SCHED_DYNAMIC chunks of `chunk` iterations handed out on demand
 * OpenCilk ignores it: cilk_for splits recursively and idle workers steal. */
enum { SCHED_STATIC = 0, SCHED_DYNAMIC = 1 };

extern char **MAIN_ARGV;                    /* set by main (OpenCilk restarts itself) */
extern const char *VERSION_NAME;            /* "seq", "openmp", ... */
void par_init(int p, int sched, int chunk); /* start threads / set workers */
void par_finish(void);

/* Step 1. pc: scratch (nnz) for p_{j|i}; P: nnz values of the joint P
 * (same pattern as W); beta: n. */
void compute_P(const csr_t *W, double u, double *pc, double *P, double *beta);
/* Step 2. F (2n) = attraction; Pm has the pattern of W and values P. */
void attraction(const csr_t *Pm, const double *Y, double *F);
/* Step 3a. Quadtree of the n points Y with leaf capacity m (bounding box,
 * Morton codes, radix sort, level-by-level node creation). */
void tree_build(tree_t *T, const double *Y, int64_t n, int m);
/* Step 3b. Centers of mass, bottom-up. */
void tree_com(tree_t *T);
/* Step 3c. Barnes-Hut walk for every point: Frep (2n, original order),
 * already divided by Z; returns Z. stats: NULL, or 2n counters (cells
 * visited, points added at leaves) per point in original order. */
double bh_repulsion(const tree_t *T, double theta, double *Frep, int64_t *stats);
/* Direct O(n^2) repulsion and Z. */
double direct_repulsion(const double *Y, int64_t n, double *Frep);
/* Step 4. grad = 4 (Fattr - Frep). */
void gradient(const double *Fa, const double *Fr, int64_t n, double *g);

#endif

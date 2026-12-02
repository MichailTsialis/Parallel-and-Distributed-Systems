/* pth.c -- Pthreads version.
 *
 * A small persistent thread pool: p-1 worker threads are created once in
 * par_init and wait on a barrier; `run(job, arg)` makes all p threads (the
 * main thread is thread 0) execute job(tid, arg) and waits for them. Thread
 * creation is therefore not paid in every phase (a tree level is a phase of
 * its own, and there are ~20 levels).
 *
 * Loops: `pfor` splits [0, n) either into p equal blocks (static) or hands
 * out chunks of `chunk` iterations from a shared atomic counter (dynamic).
 * Sums (Z) go to per-thread accumulators padded to a cache line each, so
 * two threads never write the same line (no false sharing), and are added
 * by thread 0 after the join.
 */
#include "kernels.h"
#include <pthread.h>
#include <stdatomic.h>
#include <stdint.h>

const char *VERSION_NAME = "pthreads";
#define PAR_MIN 1024 /* tree levels smaller than this run on the main thread */

typedef void (*job_fn)(int tid, void *arg);

static int NT = 1;                   /* number of threads incl. main */
static int SCHED = SCHED_DYNAMIC, CHUNK = 64;
static pthread_t *workers;
static pthread_barrier_t bar_go, bar_done, bar_in; /* start, end, inside a job */
static job_fn cur_job;
static void *cur_arg;
static int quit;

static void *worker_main(void *a) {
  const int tid = (int)(intptr_t)a;
  for (;;) {
    pthread_barrier_wait(&bar_go);
    if (quit) break;
    cur_job(tid, cur_arg);
    pthread_barrier_wait(&bar_done);
  }
  return NULL;
}

/* run job on all NT threads; returns when all have finished */
static void run(job_fn f, void *arg) {
  if (NT == 1) { f(0, arg); return; }
  cur_job = f;
  cur_arg = arg;
  pthread_barrier_wait(&bar_go); /* the barrier also publishes cur_job/cur_arg */
  f(0, arg);
  pthread_barrier_wait(&bar_done);
}

void par_init(int p, int sched, int chunk) {
  NT = p;
  SCHED = sched;
  CHUNK = chunk > 0 ? chunk : 64;
  /* barriers are initialized even for one thread: sort_job waits on bar_in */
  pthread_barrier_init(&bar_go, NULL, NT);
  pthread_barrier_init(&bar_done, NULL, NT);
  pthread_barrier_init(&bar_in, NULL, NT);
  if (NT == 1) return;
  workers = malloc(NT * sizeof *workers);
  quit = 0;
  for (int t = 1; t < NT; t++) pthread_create(&workers[t], NULL, worker_main, (void *)(intptr_t)t);
}
void par_finish(void) {
  if (NT > 1) {
    quit = 1;
    pthread_barrier_wait(&bar_go);
    for (int t = 1; t < NT; t++) pthread_join(workers[t], NULL);
    free(workers);
  }
  pthread_barrier_destroy(&bar_go);
  pthread_barrier_destroy(&bar_done);
  pthread_barrier_destroy(&bar_in);
}

/* ---- parallel for ------------------------------------------------------ */
typedef void (*body_fn)(int64_t lo, int64_t hi, int tid, void *ctx);
typedef struct {
  int64_t n;
  int sched, chunk;
  body_fn body;
  void *ctx;
  _Atomic int64_t next; /* dynamic: next unassigned iteration */
} pfor_t;

static void pfor_job(int tid, void *arg) {
  pfor_t *L = arg;
  if (L->sched == SCHED_STATIC) {
    L->body(L->n * tid / NT, L->n * (tid + 1) / NT, tid, L->ctx);
  } else {
    for (;;) {
      int64_t lo = atomic_fetch_add_explicit(&L->next, L->chunk, memory_order_relaxed);
      if (lo >= L->n) break;
      int64_t hi = lo + L->chunk < L->n ? lo + L->chunk : L->n;
      L->body(lo, hi, tid, L->ctx);
    }
  }
}
static void pfor(int64_t n, int sched, body_fn body, void *ctx) {
  pfor_t L = {n, sched, CHUNK, body, ctx, 0};
  atomic_init(&L.next, 0);
  run(pfor_job, &L);
}

typedef struct { double v; char pad[64 - sizeof(double)]; } padded_t;

/* ---- step 1 ------------------------------------------------------------- */
typedef struct { const csr_t *W; double u; double *pc, *P, *beta; } pctx_t;
static void p_cond_body(int64_t lo, int64_t hi, int tid, void *c) {
  pctx_t *x = c;
  for (int64_t i = lo; i < hi; i++) x->beta[i] = row_conditional(x->W, i, x->u, x->pc);
}
static void p_sym_body(int64_t lo, int64_t hi, int tid, void *c) {
  pctx_t *x = c;
  for (int64_t i = lo; i < hi; i++) row_symmetrize(x->W, i, x->pc, x->P);
}
void compute_P(const csr_t *W, double u, double *pc, double *P, double *beta) {
  pctx_t x = {W, u, pc, P, beta};
  pfor(W->n, SCHED, p_cond_body, &x); /* run() returns after all threads: a barrier */
  pfor(W->n, SCHED, p_sym_body, &x);
}

/* ---- step 2 ------------------------------------------------------------- */
typedef struct { const csr_t *P; const double *Y; double *F; } actx_t;
static void attr_body(int64_t lo, int64_t hi, int tid, void *c) {
  actx_t *x = c;
  for (int64_t i = lo; i < hi; i++) attr_row(x->P, x->Y, i, x->F);
}
void attraction(const csr_t *Pm, const double *Y, double *F) {
  actx_t x = {Pm, Y, F};
  pfor(Pm->n, SCHED, attr_body, &x);
}

/* ---- step 3a: tree ------------------------------------------------------ */
typedef struct {
  tree_t *T;
  const double *Y;
  int64_t n, a;      /* a: first node of the current level */
  padded_t *mm;      /* 4 per thread: xmin, xmax, ymin, ymax */
  int64_t *hist;     /* NT x RADIX_SIZE */
} tctx_t;

static void bbox_body(int64_t lo, int64_t hi, int tid, void *c) {
  tctx_t *x = c;
  const double *Y = x->Y;
  double xmin = INFINITY, xmax = -INFINITY, ymin = INFINITY, ymax = -INFINITY;
  for (int64_t i = lo; i < hi; i++) {
    xmin = fmin(xmin, Y[2 * i]); xmax = fmax(xmax, Y[2 * i]);
    ymin = fmin(ymin, Y[2 * i + 1]); ymax = fmax(ymax, Y[2 * i + 1]);
  }
  x->mm[4 * tid].v = xmin; x->mm[4 * tid + 1].v = xmax;
  x->mm[4 * tid + 2].v = ymin; x->mm[4 * tid + 3].v = ymax;
}

/* codes + radix sort + copy of the sorted points, one job; thread t owns
 * the block [n t / NT, n (t+1) / NT) in every pass */
static void sort_job(int tid, void *c) {
  tctx_t *x = c;
  tree_t *T = x->T;
  const double *Y = x->Y;
  const int64_t n = x->n, lo = n * tid / NT, hi = n * (tid + 1) / NT;
  for (int64_t i = lo; i < hi; i++) {
    T->code[i] = point_code(T, Y[2 * i], Y[2 * i + 1]);
    T->perm[i] = (int32_t)i;
  }
  uint64_t *ks = T->code, *kd = T->code_tmp;
  int32_t *vs = T->perm, *vd = T->perm_tmp;
  int64_t *h = &x->hist[(int64_t)tid * RADIX_SIZE];
  for (int pass = 0; pass < RADIX_PASSES; pass++) {
    const int shift = pass * RADIX_BITS;
    radix_hist(ks, lo, hi, shift, h);
    pthread_barrier_wait(&bar_in);           /* all histograms done */
    if (tid == 0) radix_offsets(x->hist, NT);
    pthread_barrier_wait(&bar_in);           /* offsets ready */
    radix_scatter(ks, vs, lo, hi, shift, h, kd, vd);
    pthread_barrier_wait(&bar_in);           /* pass complete */
    uint64_t *tk = ks; ks = kd; kd = tk;
    int32_t *tv = vs; vs = vd; vd = tv;
  }
  /* RADIX_PASSES is even: sorted data are in T->code, T->perm */
  for (int64_t k = lo; k < hi; k++) {
    T->Ys[2 * k] = Y[2 * T->perm[k]];
    T->Ys[2 * k + 1] = Y[2 * T->perm[k] + 1];
  }
}
static void split_body(int64_t lo, int64_t hi, int tid, void *c) {
  tctx_t *x = c;
  for (int64_t v = x->a + lo; v < x->a + hi; v++)
    x->T->node[v].nchild = (int8_t)node_split(x->T, &x->T->node[v], &x->T->split[5 * (v - x->a)]);
}
static void fill_body(int64_t lo, int64_t hi, int tid, void *c) {
  tctx_t *x = c;
  for (int64_t v = x->a + lo; v < x->a + hi; v++)
    node_fill(x->T, v, &x->T->split[5 * (v - x->a)], x->T->choff[v - x->a]);
}

void tree_build(tree_t *T, const double *Y, int64_t n, int m) {
  T->n = n;
  T->m = m;
  tctx_t x = {T, Y, n, 0, malloc(4 * NT * sizeof(padded_t)), malloc((size_t)NT * RADIX_SIZE * sizeof(int64_t))};
  pfor(n, SCHED_STATIC, bbox_body, &x);
  double xmin = x.mm[0].v, xmax = x.mm[1].v, ymin = x.mm[2].v, ymax = x.mm[3].v;
  for (int t = 1; t < NT; t++) {
    xmin = fmin(xmin, x.mm[4 * t].v); xmax = fmax(xmax, x.mm[4 * t + 1].v);
    ymin = fmin(ymin, x.mm[4 * t + 2].v); ymax = fmax(ymax, x.mm[4 * t + 3].v);
  }
  tree_set_box(T, xmin, xmax, ymin, ymax);
  run(sort_job, &x);

  tree_reserve(T, 1, 1);
  T->node[0] = (node_t){0, 0, 0, (int32_t)n, -1, 0, 0};
  T->lvl_start[0] = 0;
  T->lvl_start[1] = 1;
  T->nnodes = 1;
  int l = 0;
  while (T->lvl_start[l + 1] > T->lvl_start[l]) {
    const int64_t a = T->lvl_start[l], b = T->lvl_start[l + 1], nl = b - a;
    tree_reserve(T, T->nnodes, nl);
    x.a = a;
    if (nl >= PAR_MIN) pfor(nl, SCHED_STATIC, split_body, &x); else split_body(0, nl, 0, &x);
    int64_t off = b;
    for (int64_t v = a; v < b; v++) { T->choff[v - a] = off; off += T->node[v].nchild; }
    tree_reserve(T, off, nl);
    if (nl >= PAR_MIN) pfor(nl, SCHED_STATIC, fill_body, &x); else fill_body(0, nl, 0, &x);
    T->nnodes = off;
    l++;
    T->lvl_start[l + 1] = off;
  }
  T->nlevels = l;
  free(x.mm);
  free(x.hist);
}

/* ---- step 3b: centers of mass ------------------------------------------- */
static void com_body(int64_t lo, int64_t hi, int tid, void *c) {
  tctx_t *x = c;
  for (int64_t v = x->a + lo; v < x->a + hi; v++) node_com(x->T, v);
}
void tree_com(tree_t *T) {
  tctx_t x = {T, NULL, 0, 0, NULL, NULL};
  for (int l = T->nlevels - 1; l >= 0; l--) {
    const int64_t nl = T->lvl_start[l + 1] - T->lvl_start[l];
    x.a = T->lvl_start[l];
    if (nl >= PAR_MIN) pfor(nl, SCHED_STATIC, com_body, &x); else com_body(0, nl, 0, &x);
  }
}

/* ---- step 3c: walk -------------------------------------------------------- */
typedef struct {
  const tree_t *T;
  const double *Y;
  int64_t n;
  double theta2, iz;
  double *F;
  int64_t *stats;
  padded_t *z; /* one per thread */
} wctx_t;
static void walk_body(int64_t lo, int64_t hi, int tid, void *c) {
  wctx_t *x = c;
  double z = 0.0;
  for (int64_t k = lo; k < hi; k++) {
    double rx, ry;
    const int32_t i = x->T->perm[k];
    z += walk_point(x->T, k, x->theta2, &rx, &ry, x->stats ? &x->stats[2 * i] : NULL);
    x->F[2 * i] = rx;
    x->F[2 * i + 1] = ry;
  }
  x->z[tid].v += z; /* own padded slot: no race, no false sharing */
}
static void scale_body(int64_t lo, int64_t hi, int tid, void *c) {
  wctx_t *x = c;
  for (int64_t i = lo; i < hi; i++) x->F[i] *= x->iz;
}
double bh_repulsion(const tree_t *T, double theta, double *Frep, int64_t *stats) {
  wctx_t x = {T, NULL, T->n, theta * theta, 0, Frep, stats, calloc(NT, sizeof(padded_t))};
  pfor(T->n, SCHED, walk_body, &x);
  double Z = 0.0;
  for (int t = 0; t < NT; t++) Z += x.z[t].v;
  x.iz = 1.0 / Z;
  pfor(2 * T->n, SCHED_STATIC, scale_body, &x);
  free(x.z);
  return Z;
}

static void direct_body(int64_t lo, int64_t hi, int tid, void *c) {
  wctx_t *x = c;
  double z = 0.0;
  for (int64_t i = lo; i < hi; i++) z += direct_point(x->Y, x->n, i, &x->F[2 * i], &x->F[2 * i + 1]);
  x->z[tid].v += z;
}
double direct_repulsion(const double *Y, int64_t n, double *Frep) {
  wctx_t x = {NULL, Y, n, 0, 0, Frep, NULL, calloc(NT, sizeof(padded_t))};
  pfor(n, SCHED_STATIC, direct_body, &x);
  double Z = 0.0;
  for (int t = 0; t < NT; t++) Z += x.z[t].v;
  x.iz = 1.0 / Z;
  pfor(2 * n, SCHED_STATIC, scale_body, &x);
  free(x.z);
  return Z;
}

/* ---- step 4 --------------------------------------------------------------- */
typedef struct { const double *a, *r; double *g; } gctx_t;
static void grad_body(int64_t lo, int64_t hi, int tid, void *c) {
  gctx_t *x = c;
  for (int64_t i = lo; i < hi; i++) x->g[i] = 4.0 * (x->a[i] - x->r[i]);
}
void gradient(const double *Fa, const double *Fr, int64_t n, double *g) {
  gctx_t x = {Fa, Fr, g};
  pfor(2 * n, SCHED_STATIC, grad_body, &x);
}

/* main.c -- driver shared by the four versions.
 *
 *   tsne_<version> data/<graph> [options]
 *     -p P        threads (default 1)
 *     -m M        quadtree leaf capacity (default 16)
 *     -t THETA    opening angle (default: theta from <graph>-Y0.mat)
 *     -u U        perplexity (default: u from <graph>-Y0.mat)
 *     -r R        timed repeats (default 5); -w W warm-up repeats (default 1)
 *     -s static|dynamic, -c CHUNK   scheduling of irregular loops
 *     --csv FILE     append one row per (repeat, phase) to FILE
 *     --checks FILE  append the errors vs the reference to FILE
 *     --out FILE     save beta, Fattr, Frep, Z to FILE (.mat, v7.3)
 *     --agree FILE   compare beta, Fattr, Frep, Z with FILE (another version)
 *     --direct       also time the direct O(n^2) repulsion (phase "direct")
 *     --stats FILE   write per-point walk counters (cells, leaf points)
 *     --subset N     repulsion only, on N points drawn at random (seed 1)
 *                    from Y0: phases build, com, walk, direct
 *     --tag TEXT     free text stored in the CSV "tag" column
 * File reading is not timed. Every phase is timed separately.
 */
#include "kernels.h"
#include "../starter/data.h"
#include <matio.h>
#include <stdio.h>
#include <string.h>
#include <time.h>

#ifndef GIT_COMMIT
#define GIT_COMMIT "unknown"
#endif

char **MAIN_ARGV;

static double now(void) {
  struct timespec t;
  clock_gettime(CLOCK_MONOTONIC, &t);
  return t.tv_sec + 1e-9 * t.tv_nsec;
}

/* max |x - r| / max |r| over len entries */
static double relerr(const double *x, const double *r, int64_t len) {
  double e = 0, m = 0;
  for (int64_t k = 0; k < len; k++) {
    e = fmax(e, fabs(x[k] - r[k]));
    m = fmax(m, fabs(r[k]));
  }
  return m > 0 ? e / m : e;
}
static double abserr(const double *x, const double *r, int64_t len) {
  double e = 0;
  for (int64_t k = 0; k < len; k++) e = fmax(e, fabs(x[k] - r[k]));
  return e;
}

static int write_var(mat_t *f, const char *name, const double *x, size_t r, size_t c) {
  size_t dims[2] = {r, c};
  matvar_t *v = Mat_VarCreate(name, MAT_C_DOUBLE, MAT_T_DOUBLE, 2, dims, (void *)x, MAT_F_DONT_COPY_DATA);
  int e = Mat_VarWrite(f, v, MAT_COMPRESSION_ZLIB);
  Mat_VarFree(v);
  return e;
}
static double *read_var(mat_t *f, const char *name, size_t want) {
  matvar_t *v = Mat_VarRead(f, name);
  if (!v) return NULL;
  size_t len = 1;
  for (int d = 0; d < v->rank; d++) len *= v->dims[d];
  double *x = NULL;
  if (len == want && v->data_type == MAT_T_DOUBLE) {
    x = malloc(len * sizeof *x);
    memcpy(x, v->data, len * sizeof *x);
  }
  Mat_VarFree(v);
  return x;
}

static void tree_alloc(tree_t *T, int64_t n) {
  memset(T, 0, sizeof *T);
  T->code = malloc(n * sizeof *T->code);
  T->code_tmp = malloc(n * sizeof *T->code_tmp);
  T->perm = malloc(n * sizeof *T->perm);
  T->perm_tmp = malloc(n * sizeof *T->perm_tmp);
  T->Ys = malloc(2 * n * sizeof *T->Ys);
}
static void tree_free(tree_t *T) {
  free(T->code); free(T->code_tmp); free(T->perm); free(T->perm_tmp);
  free(T->Ys); free(T->node); free(T->split); free(T->choff);
}

static int cmp_median(const void *a, const void *b) {
  double x = *(const double *)a, y = *(const double *)b;
  return (x > y) - (x < y);
}

int main(int argc, char **argv) {
  if (argc < 2) { fprintf(stderr, "usage: %s data/<graph> [options]\n", argv[0]); return 1; }
  const char *base = argv[1];
  int p = 1, m = 16, R = 5, Wu = 1, sched = SCHED_DYNAMIC, chunk = 0, do_direct = 0;
  double theta = -1, u = -1;
  int64_t subset = 0;
  const char *csv = NULL, *checks = NULL, *out = NULL, *agree = NULL, *statsf = NULL, *tag = "";
  for (int a = 2; a < argc; a++) {
    const char *o = argv[a];
    const char *v = a + 1 < argc ? argv[a + 1] : "";
    if (!strcmp(o, "-p")) p = atoi(v), a++;
    else if (!strcmp(o, "-m")) m = atoi(v), a++;
    else if (!strcmp(o, "-t")) theta = atof(v), a++;
    else if (!strcmp(o, "-u")) u = atof(v), a++;
    else if (!strcmp(o, "-r")) R = atoi(v), a++;
    else if (!strcmp(o, "-w")) Wu = atoi(v), a++;
    else if (!strcmp(o, "-c")) chunk = atoi(v), a++;
    else if (!strcmp(o, "-s")) sched = !strcmp(v, "static") ? SCHED_STATIC : SCHED_DYNAMIC, a++;
    else if (!strcmp(o, "--csv")) csv = v, a++;
    else if (!strcmp(o, "--checks")) checks = v, a++;
    else if (!strcmp(o, "--out")) out = v, a++;
    else if (!strcmp(o, "--agree")) agree = v, a++;
    else if (!strcmp(o, "--stats")) statsf = v, a++;
    else if (!strcmp(o, "--subset")) subset = atoll(v), a++;
    else if (!strcmp(o, "--tag")) tag = v, a++;
    else if (!strcmp(o, "--direct")) do_direct = 1;
    else { fprintf(stderr, "unknown option %s\n", o); return 1; }
  }
  if (p < 1) p = 1;
  if (m < 1) m = 1;
  MAIN_ARGV = argv;
  par_init(p, sched, chunk); /* before reading: OpenCilk may restart the program */
  const char *gname = strrchr(base, '/') ? strrchr(base, '/') + 1 : base;

  /* ---- read (not timed) ---- */
  graph_t G; state_t S; ref_t Ref;
  if (read_graph(base, &G) || read_state(base, &S)) return 1;
  int have_ref = read_ref(base, &Ref) == 0;
  if (theta < 0) theta = S.theta;
  if (u < 0) u = S.u;
  int64_t n = G.n;

  csr_t W = {n, G.nnz, G.colptr, malloc(G.nnz * sizeof(int32_t)), G.val};
  for (int64_t k = 0; k < G.nnz; k++) W.col[k] = (int32_t)G.row[k];
  free(G.row);
  G.row = NULL;

  /* subset mode: only the repulsion, on nr points */
  int64_t nr = n;
  double *Yr = S.Y0;
  if (subset > 0) {
    nr = subset < n ? subset : n;
    int32_t *idx = malloc(n * sizeof *idx);
    for (int64_t i = 0; i < n; i++) idx[i] = (int32_t)i;
    uint64_t s = 1; /* fixed seed: xorshift64, partial Fisher-Yates */
    for (int64_t i = 0; i < nr; i++) {
      s ^= s << 13; s ^= s >> 7; s ^= s << 17;
      int64_t j = i + (int64_t)(s % (uint64_t)(n - i));
      int32_t t = idx[i]; idx[i] = idx[j]; idx[j] = t;
    }
    Yr = malloc(2 * nr * sizeof *Yr);
    for (int64_t i = 0; i < nr; i++) { Yr[2 * i] = S.Y0[2 * idx[i]]; Yr[2 * i + 1] = S.Y0[2 * idx[i] + 1]; }
    free(idx);
  }

  double *pc = malloc(W.nnz * sizeof *pc), *Pv = malloc(W.nnz * sizeof *Pv);
  double *beta = malloc(n * sizeof *beta);
  double *Fa = calloc(2 * n, sizeof *Fa), *Fr = malloc(2 * nr * sizeof *Fr);
  double *Fd = do_direct ? malloc(2 * nr * sizeof *Fd) : NULL;
  double *g = malloc(2 * n * sizeof *g);
  int64_t *stats = statsf ? calloc(2 * nr, sizeof *stats) : NULL;
  csr_t Pm = {n, W.nnz, W.rowptr, W.col, Pv};
  tree_t T;
  tree_alloc(&T, nr);

  enum { PH_P, PH_ATTR, PH_BUILD, PH_COM, PH_WALK, PH_GRAD, PH_TOTAL, PH_DIRECT, NPH };
  const char *phname[NPH] = {"P", "attraction", "build", "com", "walk", "gradient", "total", "direct"};
  double *tm = calloc((size_t)NPH * (R > 0 ? R : 1), sizeof *tm);
  double Z = 0, Zd = 0;

  FILE *fc = NULL;
  if (csv) {
    fc = fopen(csv, "a");
    fseek(fc, 0, SEEK_END);
    if (ftell(fc) == 0)
      fprintf(fc, "datetime,commit,graph,n,edges,version,p,theta,m,schedule,chunk,subset,repeat,phase,seconds,tag\n");
  }
  char dt[32];
  time_t tt = time(NULL);
  strftime(dt, sizeof dt, "%Y-%m-%dT%H:%M:%S", localtime(&tt));

  for (int r = -Wu; r < R; r++) {
    double t[NPH] = {0};
    double t0;
    if (!subset) {
      t0 = now(); compute_P(&W, u, pc, Pv, beta); t[PH_P] = now() - t0;
      t0 = now(); attraction(&Pm, S.Y0, Fa); t[PH_ATTR] = now() - t0;
    }
    t0 = now(); tree_build(&T, Yr, nr, m); t[PH_BUILD] = now() - t0;
    t0 = now(); tree_com(&T); t[PH_COM] = now() - t0;
    if (stats) memset(stats, 0, 2 * nr * sizeof *stats);
    t0 = now(); Z = bh_repulsion(&T, theta, Fr, stats); t[PH_WALK] = now() - t0;
    if (!subset) { t0 = now(); gradient(Fa, Fr, n, g); t[PH_GRAD] = now() - t0; }
    for (int ph = 0; ph < PH_TOTAL; ph++) t[PH_TOTAL] += t[ph];
    if (do_direct) { t0 = now(); Zd = direct_repulsion(Yr, nr, Fd); t[PH_DIRECT] = now() - t0; }
    if (r < 0) continue; /* warm-up */
    for (int ph = 0; ph < NPH; ph++) {
      tm[ph * R + r] = t[ph];
      if (ph == PH_DIRECT && !do_direct) continue;
      if (subset && (ph == PH_P || ph == PH_ATTR || ph == PH_GRAD)) continue;
      if (fc)
        fprintf(fc, "%s,%s,%s,%lld,%lld,%s,%d,%g,%d,%s,%d,%lld,%d,%s,%.9f,%s\n", dt, GIT_COMMIT, gname,
                (long long)nr, (long long)(W.nnz / 2), VERSION_NAME, p, theta, m,
                sched == SCHED_STATIC ? "static" : "dynamic", chunk, (long long)subset, r, phname[ph], t[ph], tag);
    }
  }
  if (fc) fclose(fc);
  par_finish();

  printf("%s %s p=%d n=%lld edges=%lld theta=%g m=%d nodes=%lld levels=%d\n", VERSION_NAME, gname, p,
         (long long)nr, (long long)(W.nnz / 2), theta, m, (long long)T.nnodes, T.nlevels);
  { /* leaf statistics: points per leaf, leaves that could not be split */
    int64_t nleaf = 0, big = 0, maxc = 0;
    for (int64_t v = 0; v < T.nnodes; v++)
      if (T.node[v].nchild == 0) {
        nleaf++;
        if (T.node[v].count > m) big++;
        if (T.node[v].count > maxc) maxc = T.node[v].count;
      }
    printf("  tree: %lld leaves, mean %.1f points/leaf, max %lld, %lld leaves over capacity (at max depth)\n",
           (long long)nleaf, (double)nr / nleaf, (long long)maxc, (long long)big);
  }
  if (R > 0)
    for (int ph = 0; ph < NPH; ph++) {
      if (ph == PH_DIRECT && !do_direct) continue;
      qsort(&tm[ph * R], R, sizeof(double), cmp_median);
      printf("  %-10s median %10.6f s  (min %.6f, max %.6f)\n", phname[ph], tm[ph * R + R / 2], tm[ph * R],
             tm[ph * R + R - 1]);
    }

  /* ---- errors vs the reference (theta = 0.1 Barnes-Hut) ---- */
  double eb = NAN, eba = NAN, ea = NAN, er = NAN, ez = NAN, ed = NAN, edz = NAN;
  if (have_ref && !subset) {
    eba = abserr(beta, Ref.beta, n);
    eb = relerr(beta, Ref.beta, n);
    ea = relerr(Fa, Ref.Fattr, 2 * n);
    er = relerr(Fr, Ref.Frep, 2 * n);
    ez = fabs(Z - Ref.Z) / Ref.Z;
    if (do_direct) { ed = relerr(Fd, Ref.Frep, 2 * n); edz = fabs(Zd - Ref.Z) / Ref.Z; }
    printf("  vs reference: beta max abs err %.3e (rel %.3e), Fattr %.3e, Frep %.3e, Z %.3e (Z = %.10g, ref %.10g)\n",
           eba, eb, ea, er, ez, Z, Ref.Z);
    if (do_direct) printf("  direct vs reference: Frep %.3e, Z %.3e\n", ed, edz);
  }
  if (do_direct) printf("  BH vs direct (theta=%g): Frep %.3e, Z %.3e\n", theta, relerr(Fr, Fd, 2 * nr), fabs(Z - Zd) / Zd);
  if (checks && !subset) {
    FILE *f = fopen(checks, "a");
    fseek(f, 0, SEEK_END);
    if (ftell(f) == 0)
      fprintf(f, "datetime,commit,graph,version,p,theta,m,beta_abs,beta_rel,Fattr_rel,Frep_rel,Z_rel,direct_Frep_rel,direct_Z_rel,Z\n");
    fprintf(f, "%s,%s,%s,%s,%d,%g,%d,%.3e,%.3e,%.3e,%.3e,%.3e,%.3e,%.3e,%.12g\n", dt, GIT_COMMIT, gname, VERSION_NAME,
            p, theta, m, eba, eb, ea, er, ez, ed, edz, Z);
    fclose(f);
  }

  if (statsf) { /* per-point walk counters, original order: cells, points */
    FILE *f = fopen(statsf, "w");
    fprintf(f, "cells,points\n");
    for (int64_t i = 0; i < nr; i++) fprintf(f, "%lld,%lld\n", (long long)stats[2 * i], (long long)stats[2 * i + 1]);
    fclose(f);
    int64_t cmin = INT64_MAX, cmax = 0, pmin = INT64_MAX, pmax = 0;
    double cs = 0, ps = 0;
    for (int64_t i = 0; i < nr; i++) {
      int64_t c = stats[2 * i], q = stats[2 * i + 1];
      cmin = c < cmin ? c : cmin; cmax = c > cmax ? c : cmax;
      pmin = q < pmin ? q : pmin; pmax = q > pmax ? q : pmax;
      cs += c; ps += q;
    }
    printf("  walk: cells visited per point min %lld mean %.1f max %lld; leaf points per point min %lld mean %.1f max %lld\n",
           (long long)cmin, cs / nr, (long long)cmax, (long long)pmin, ps / nr, (long long)pmax);
  }

  if (out && !subset) {
    mat_t *f = Mat_CreateVer(out, NULL, MAT_FT_MAT73);
    if (!f) { fprintf(stderr, "cannot create %s\n", out); return 1; }
    write_var(f, "beta", beta, n, 1);
    write_var(f, "Fattr", Fa, 2, n);
    write_var(f, "Frep", Fr, 2, n);
    write_var(f, "Z", &Z, 1, 1);
    write_var(f, "theta", &theta, 1, 1);
    double md = m;
    write_var(f, "leaf_capacity", &md, 1, 1);
    Mat_Close(f);
  }
  if (agree && !subset) { /* compare with another version's saved output */
    mat_t *f = Mat_Open(agree, MAT_ACC_RDONLY);
    if (!f) { fprintf(stderr, "cannot open %s\n", agree); return 1; }
    double *ob = read_var(f, "beta", n), *oa = read_var(f, "Fattr", 2 * n), *orp = read_var(f, "Frep", 2 * n),
           *oz = read_var(f, "Z", 1);
    Mat_Close(f);
    if (!ob || !oa || !orp || !oz) { fprintf(stderr, "%s: missing variables\n", agree); return 1; }
    printf("  agreement with %s: beta %.3e, Fattr %.3e, Frep %.3e, Z %.3e\n", agree, relerr(beta, ob, n),
           relerr(Fa, oa, 2 * n), relerr(Fr, orp, 2 * n), fabs(Z - *oz) / *oz);
    free(ob); free(oa); free(orp); free(oz);
  }

  tree_free(&T);
  free(pc); free(Pv); free(beta); free(Fa); free(Fr); free(Fd); free(g); free(stats); free(tm);
  free(W.col);
  if (Yr != S.Y0) free(Yr);
  free_graph(&G); free(S.Y0);
  if (have_ref) { free(Ref.beta); free(Ref.Fattr); free(Ref.Frep); }
  return 0;
}

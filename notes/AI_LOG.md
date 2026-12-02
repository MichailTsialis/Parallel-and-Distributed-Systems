# AI log (append-only)

All code, scripts and drafts in this repository were written with Claude Code
(Anthropic, model Claude Opus 5.5) working from README.md and CLAUDE.md, with the
user directing. Entries below: what was generated, and what was wrong or had to be fixed.

## 2026-12-02 — Setup
- Generated: folder layout, notes, machine.md, a scratch program checking the data
  (sorted rows, symmetric pattern, no diagonal).
- Wrong: first search for the guide missed it because the upload was named `CLAUDE (1).md`;
  renamed to CLAUDE.md. First package install was launched before its log directory existed
  and silently failed (exit 1); re-run.

## 2026-12-02 — Sequential pipeline (src/core.h, seq.c, main.c)
- Generated all sequential kernels and the driver.
- Wrong: a first `spread_bits` Morton helper used bit masks for 3D interleaving (copied pattern),
  which would give wrong codes in 2D. Noticed on review before use; deleted, replaced with a
  simple loop interleave (`morton2`). Never ran.
- Compiler warnings (misleading indentation of one-line ifs) fixed.
- First push failed: codespace token cannot write to the user's repository (403).

## 2026-12-02 — Parallel versions (omp.c, pth.c, cilk.c)
- Generated all three. Two bugs of mine, both caught by checks (details in BUGS.md):
  Pthreads p=1 used uninitialized barriers (SIGFPE); OpenCilk set CILK_NWORKERS too late, so p was
  ignored. The second would have silently corrupted all OpenCilk speedups.
- Tried to lower vm.mmap_rnd_bits with sudo to run ThreadSanitizer; blocked by the permission
  policy; left undone.

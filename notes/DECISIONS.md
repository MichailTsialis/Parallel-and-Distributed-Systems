# Decisions (append-only)

## 2026-12-02 — Keep the provided reader; own CSR copy with 32-bit column indices
What: read with `starter/data.c` (matio), then copy W into our own CSR (int64 row pointers,
int32 column indices, double values). W is symmetric, so CSC = CSR.
Why: half the index traffic in the sparse product (attraction is memory bound); n < 2^31
for every graph of "about a million nodes".
Evidence: all three graphs checked (scratch program): rows sorted, pattern symmetric with
equal values, no diagonal; unweighted graphs have all w = 1.
Alternatives rejected: int64 indices from the reader (twice the bytes per edge).

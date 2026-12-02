# Build the four versions. OpenCilk's clang is used for the Cilk version only;
# gcc for sequential, OpenMP and Pthreads.
#   make            -> ../bin/tsne_seq tsne_openmp tsne_pthreads tsne_opencilk
CC       ?= gcc
CILKCC   ?= /opt/opencilk-3.0.0/bin/clang
OPT      ?= -O3 -march=native
CFLAGS   := $(OPT) -Wall -Wextra -Wno-unused-parameter -std=gnu11
COMMIT   := $(shell git rev-parse --short HEAD 2>/dev/null)$(shell git diff --quiet HEAD -- . 2>/dev/null || echo -dirty)
DEFS     := -DGIT_COMMIT=\"$(COMMIT)\"
MATIO    := $(shell pkg-config --libs matio 2>/dev/null || echo -lmatio)
COMMON   := main.c ../starter/data.c
HDRS     := core.h kernels.h ../starter/data.h
BIN      := ../bin

all: $(BIN)/tsne_seq $(BIN)/tsne_openmp $(BIN)/tsne_pthreads $(BIN)/tsne_opencilk

$(BIN)/tsne_seq: seq.c $(COMMON) $(HDRS)
	@mkdir -p $(BIN)
	$(CC) $(CFLAGS) $(DEFS) -o $@ seq.c $(COMMON) $(MATIO) -lm
$(BIN)/tsne_openmp: omp.c $(COMMON) $(HDRS)
	@mkdir -p $(BIN)
	$(CC) $(CFLAGS) $(DEFS) -fopenmp -o $@ omp.c $(COMMON) $(MATIO) -lm
$(BIN)/tsne_pthreads: pth.c $(COMMON) $(HDRS)
	@mkdir -p $(BIN)
	$(CC) $(CFLAGS) $(DEFS) -pthread -o $@ pth.c $(COMMON) $(MATIO) -lm
$(BIN)/tsne_opencilk: cilk.c $(COMMON) $(HDRS)
	@mkdir -p $(BIN)
	$(CILKCC) $(CFLAGS) $(DEFS) -fopencilk -o $@ cilk.c $(COMMON) $(MATIO) -lm
# sequential code compiled with OpenCilk's clang: separates compiler effects
# from runtime effects when comparing versions
$(BIN)/tsne_seq_clang: seq.c $(COMMON) $(HDRS)
	@mkdir -p $(BIN)
	$(CILKCC) $(CFLAGS) $(DEFS) -o $@ seq.c $(COMMON) $(MATIO) -lm

clean:
	rm -f $(BIN)/tsne_*
.PHONY: all clean

$(BIN)/diag: diag.c ../starter/data.c $(HDRS)
	@mkdir -p $(BIN)
	$(CC) $(CFLAGS) -o $@ diag.c ../starter/data.c $(MATIO) -lm

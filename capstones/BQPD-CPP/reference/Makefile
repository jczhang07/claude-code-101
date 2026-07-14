# Reference build of the ORIGINAL Fortran77 BQPD (dense + sparse paths).
#
# Purpose: produce the golden output for avgas.d / avgas.s that the C++ port
# must match. The shipped .f files carry a 2-line non-Fortran preamble
# ("christen this file ..." / "cut here >>>") and bqpd.f has CRLF line endings;
# we sanitize both into build/ before compiling. The originals in ../src are
# never touched.
#
# This is an AI-assisted build harness for R. Fletcher's BQPD
# (Copyright, University of Dundee). See ../NOTICE.

FC      := gfortran
FFLAGS  := -O2 -std=legacy -w
SRC     := ../src
BUILD   := build
GOLDEN  := golden

# Dense object set (mirrors the original make_qp but swaps sparse -> dense).
DENSE_SRCS  := QPdriverd bqpd auxil denseL denseA util
DENSE_OBJS  := $(addprefix $(BUILD)/,$(addsuffix .o,$(DENSE_SRCS)))
# Sparse object set (matches the original make_qp).
SPARSE_SRCS := QPdrivers bqpd auxil sparseL sparseA util
SPARSE_OBJS := $(addprefix $(BUILD)/,$(addsuffix .o,$(SPARSE_SRCS)))

.PHONY: all golden golden-sparse clean

all: $(BUILD)/bqpd_dense $(BUILD)/bqpd_sparse

# Strip the 2-line preamble and CR characters, then compile.
$(BUILD)/%.f: $(SRC)/%.f
	@mkdir -p $(BUILD)
	@tail -n +3 $< | tr -d '\r' > $@

$(BUILD)/%.o: $(BUILD)/%.f
	$(FC) $(FFLAGS) -c $< -o $@

# QPdriverd and QPdrivers both define `gdotx`/`program driver`, so build each
# driver into its own executable (never link both driver objects together).
$(BUILD)/bqpd_dense: $(DENSE_OBJS)
	$(FC) $(FFLAGS) $(DENSE_OBJS) -o $@

$(BUILD)/bqpd_sparse: $(SPARSE_OBJS)
	$(FC) $(FFLAGS) $(SPARSE_OBJS) -o $@

# Capture golden output. The driver reads "problem nout iprint mode" then,
# because avgas.{d,s} has ng=0, the tridiagonal-Toeplitz Hessian params.
# avgas has Hessian diagonal 4, offdiagonal -1 (per INSTALL_QP notes).
golden: $(BUILD)/bqpd_dense
	@mkdir -p $(GOLDEN)
	@cp $(SRC)/avgas.d $(BUILD)/avgas.d
	@cd $(BUILD) && printf 'avgas 6 1 0\n4 -1\n' | ./bqpd_dense > ../$(GOLDEN)/avgas.d.out 2>&1 || true
	@echo "=== golden/avgas.d.out ==="
	@cat $(GOLDEN)/avgas.d.out

golden-sparse: $(BUILD)/bqpd_sparse
	@mkdir -p $(GOLDEN)
	@cp $(SRC)/avgas.s $(BUILD)/avgas.s
	@cd $(BUILD) && printf 'avgas 6 1 0\n4 -1\n' | ./bqpd_sparse > ../$(GOLDEN)/avgas.s.out 2>&1 || true
	@echo "=== golden/avgas.s.out ==="
	@cat $(GOLDEN)/avgas.s.out

clean:
	rm -rf $(BUILD)

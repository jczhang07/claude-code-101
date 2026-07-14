### Compile & link the original Fortran77 QP solver (dense and sparse variants)
#
# Builds two executables that share the solver core (bqpd, auxil, util):
#   bqpd_dense   = QPdriverd + denseL  + denseA   (reads *.d data, e.g. avgas.d)
#   bqpd_sparse  = QPdrivers + sparseL + sparseA  (reads *.s data, e.g. avgas.s)
#
# The two drivers each define `program driver` and `subroutine gdotx`, so they
# must be linked into SEPARATE executables (never link both driver objects, nor
# both denseX and sparseX, into one program).
#
# Run either as, e.g.:   ./bqpd_dense    then type  "avgas 6 1 0"  and  "4 -1"
#                        ./bqpd_sparse   then type  "avgas 6 1 0"  and  "4 -1"

# ... compiler (gfortran; -std=legacy accepts this f77 source, incl. bqpd.f's
#     CR line endings). Override on the command line, e.g.  make FORTRAN=f77
FORTRAN  = gfortran

# ... compiler options
LOPTIONS = -O2 -std=legacy -w
COPTIONS = $(LOPTIONS) -c

# ... LaTeX engine for the manual (bqpd.tex -> bqpd.pdf)
LATEX    = pdflatex

# ... object files shared by both variants, plus the per-variant objects
COMMON      = bqpd.o auxil.o util.o
DENSE_OBJ   = QPdriverd.o denseL.o denseA.o  $(COMMON)
SPARSE_OBJ  = QPdrivers.o sparseL.o sparseA.o $(COMMON)

# ... default: build both executables and the manual
all: bqpd_dense bqpd_sparse bqpd.pdf

# ... compilation stage
.SUFFIXES: .o .f
.f.o:
	$(FORTRAN) $(COPTIONS) $<

# ... link and create the two executables
bqpd_dense: $(DENSE_OBJ)
	$(FORTRAN) $(LOPTIONS) $(DENSE_OBJ) -o bqpd_dense

bqpd_sparse: $(SPARSE_OBJ)
	$(FORTRAN) $(LOPTIONS) $(SPARSE_OBJ) -o bqpd_sparse

# ... typeset the user manual (two passes to resolve cross-references), then
#     remove the LaTeX intermediates. -halt-on-error so a failure stops make.
bqpd.pdf: bqpd.tex
	$(LATEX) -interaction=nonstopmode -halt-on-error bqpd.tex
	$(LATEX) -interaction=nonstopmode -halt-on-error bqpd.tex
	rm -f bqpd.aux bqpd.log bqpd.toc bqpd.out

clean:
	rm -f *.o bqpd_dense bqpd_sparse
	rm -f bqpd.pdf bqpd.aux bqpd.log bqpd.toc bqpd.out

// BQPD-CPP: thread-safe C++ port of BQPD.
// Original: Copyright, University of Dundee (R. Fletcher), June 1996.
// This file is an AI-assisted translation / derivative work. See ../../../NOTICE.
//
// matrix_a.hpp — the MatrixA abstract interface (the "A representation").
//
// In Fortran, denseA.f and sparseA.f expose the SAME set of subroutine names;
// you link exactly one. That link-time polymorphism becomes this abstract base
// with DenseA / SparseA subclasses. The (a,la) matrix payload that every
// Fortran routine passed around becomes the concrete object's own members, so
// it drops out of the argument lists.
//
// Column 0 holds the objective's linear term (c/g); columns 1:m are the general
// constraints. `n` rows. `aiscpri2` is intentionally NOT here (unused in dense;
// private with a different signature in sparse).

#ifndef BQPD_MATRIX_A_HPP
#define BQPD_MATRIX_A_HPP

#include "bqpd/array_view.hpp"
#include "bqpd/config.hpp"

namespace bqpd {

class MatrixA {
 public:
  virtual ~MatrixA() = default;

  // saipy(s,a,la,i,y,n): y := y + s * a_i
  virtual void saipy(bqpd_real s, long i, RView y, long n) = 0;

  // isaipy(s,a,la,i,y,n,lr,li): indirectly-addressed saxpy with column i
  virtual void isaipy(bqpd_real s, long i, RView y, long n, IView lr,
                      IView li) = 0;

  // isaipy1(...,m1): as isaipy but restricted to the A_1 block (first m1)
  virtual void isaipy1(bqpd_real s, long i, RView y, long n, IView lr, IView li,
                       long m1) = 0;

  // aiscpr(n,a,la,i,x,b): b + a_i . x
  virtual bqpd_real aiscpr(long n, long i, RView x, bqpd_real b) = 0;

  // daiscpr: same, accumulated in double (always-double accum_t)
  virtual accum_t daiscpr(long n, long i, RView x, accum_t b) = 0;

  // aiscpri(...,lr,li): b + P(a_i) . x  (indirectly addressed)
  virtual bqpd_real aiscpri(long n, long i, RView x, bqpd_real b, IView lr,
                            IView li) = 0;

  // daiscpri: double-accumulated aiscpri
  virtual accum_t daiscpri(long n, long i, RView x, accum_t b, IView lr,
                           IView li) = 0;

  // aiscpri1(...,m1): indirect scalar product restricted to A_1
  virtual bqpd_real aiscpri1(long n, long i, RView x, bqpd_real b, IView lr,
                             IView li, long m1) = 0;

  // ailen(n,a,la,i): L2 length of column i
  virtual bqpd_real ailen(long n, long i) = 0;

  // iscatter(a,la,i,li,an,n): scatter column i into an via permutation li
  virtual void iscatter(long i, IView li, RView an, long n) = 0;

  // iunscatter: undo iscatter (no-op for dense)
  virtual void iunscatter(long i, IView li, RView an, long n) = 0;

  // aij(i,j,a,la): element A(i,j)
  virtual bqpd_real aij(long i, long j) = 0;

  // cscale: constraint/variable scaling helper (pre-processing)
  virtual void cscale(long n, long m, RView x, RView bl, RView bu, RView s,
                      int menu, int& ifail) = 0;
};

// Dense A stored column-major as a(la,0:m) with column stride la >= n.
class DenseA : public MatrixA {
 public:
  DenseA(bqpd_real* a, long la) : a_(a, la) {}

  void saipy(bqpd_real s, long i, RView y, long n) override;
  void isaipy(bqpd_real s, long i, RView y, long n, IView lr, IView li) override;
  void isaipy1(bqpd_real s, long i, RView y, long n, IView lr, IView li,
               long m1) override;
  bqpd_real aiscpr(long n, long i, RView x, bqpd_real b) override;
  accum_t daiscpr(long n, long i, RView x, accum_t b) override;
  bqpd_real aiscpri(long n, long i, RView x, bqpd_real b, IView lr,
                    IView li) override;
  accum_t daiscpri(long n, long i, RView x, accum_t b, IView lr,
                   IView li) override;
  bqpd_real aiscpri1(long n, long i, RView x, bqpd_real b, IView lr, IView li,
                     long m1) override;
  bqpd_real ailen(long n, long i) override;
  void iscatter(long i, IView li, RView an, long n) override;
  void iunscatter(long i, IView li, RView an, long n) override;
  bqpd_real aij(long i, long j) override;
  void cscale(long n, long m, RView x, RView bl, RView bu, RView s, int menu,
              int& ifail) override;

 private:
  AView a_;
};

// Sparse A in the BQPD compressed-column format (see sparseA.f):
//   a(1..nnza)    nonzero values (1-based)
//   la(0..lamax)  0-based integer array: la(0) points to the column-pointer
//                 block; la(la(0)+i) is the a()-location of the first nonzero of
//                 column i (i=0..m); la(1..nnza) are the row indices of a().
// SparseA stores a 1-based RView over a() and a 0-based IView over la().
class SparseA : public MatrixA {
 public:
  // `a` points to a(1) (1-based values); `la` points to la(0) (0-based array).
  SparseA(bqpd_real* a, int* la) : a_(a), la0_(la) {}

  void saipy(bqpd_real s, long i, RView y, long n) override;
  void isaipy(bqpd_real s, long i, RView y, long n, IView lr, IView li) override;
  void isaipy1(bqpd_real s, long i, RView y, long n, IView lr, IView li,
               long m1) override;
  bqpd_real aiscpr(long n, long i, RView x, bqpd_real b) override;
  accum_t daiscpr(long n, long i, RView x, accum_t b) override;
  bqpd_real aiscpri(long n, long i, RView x, bqpd_real b, IView lr,
                    IView li) override;
  accum_t daiscpri(long n, long i, RView x, accum_t b, IView lr,
                   IView li) override;
  bqpd_real aiscpri1(long n, long i, RView x, bqpd_real b, IView lr, IView li,
                     long m1) override;
  bqpd_real ailen(long n, long i) override;
  void iscatter(long i, IView li, RView an, long n) override;
  void iunscatter(long i, IView li, RView an, long n) override;
  bqpd_real aij(long i, long j) override;
  void cscale(long n, long m, RView x, RView bl, RView bu, RView s, int menu,
              int& ifail) override;

  // Raw sparse structure, needed by SparseL's ordering/factoring internals
  // (which read the column pattern directly, not just through the ops above).
  RView values() const { return a_; }   // a(j), j>=1
  IView0 la() const { return la0_; }     // la(k), k>=0
  // aiscpri2(rowi,coli,ws,di,im,pri,li): sparse-private block scalar product
  // used only by SparseL. Not part of the MatrixA interface (dense's aiscpri2
  // is unused / has a different signature). `coli` is already n-adjusted by the
  // caller (matches sparseL passing lc(i)-n).
  bqpd_real aiscpri2(long rowi, long coli, RView ws, bqpd_real di, long im,
                     long pri, IView li) const;

 private:
  RView a_;    // a_(j) == Fortran a(j), j>=1
  IView0 la0_; // la0_(k) == Fortran la(k), k>=0  (0-based view)
};

} // namespace bqpd

#endif // BQPD_MATRIX_A_HPP

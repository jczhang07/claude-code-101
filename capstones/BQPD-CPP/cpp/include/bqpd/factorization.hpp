// BQPD-CPP: thread-safe C++ port of BQPD.
// Original: Copyright, University of Dundee (R. Fletcher), June 1996.
// This file is an AI-assisted translation / derivative work. See ../../../NOTICE.
//
// factorization.hpp — the Factorization abstract interface (basis-matrix code).
//
// denseL.f and sparseL.f expose the SAME six public routines; you link one.
// That becomes this abstract base with DenseL / SparseL subclasses. Both call
// back into the MatrixA interface for column operations. All former COMMON
// state (/densec/, /factorc/, /mxm1c/, ...) lives in SolverContext, so the
// Factorization object itself is stateless and trivially thread-safe.
//
// aa (=ws(lu1) in the Fortran) and ll (=lws(ll1)) are the real/integer slices
// of the caller's workspace reserved for the basis-matrix code.

#ifndef BQPD_FACTORIZATION_HPP
#define BQPD_FACTORIZATION_HPP

#include "bqpd/array_view.hpp"
#include "bqpd/config.hpp"
#include "bqpd/context.hpp"
#include "bqpd/matrix_a.hpp"

namespace bqpd {

class Factorization {
 public:
  virtual ~Factorization() = default;

  // start_up(n,nm,nmi,a,la,nk,e,ls,aa,ll,mode,ifail)
  virtual void start_up(SolverContext& ctx, MatrixA& A, long n, long nm,
                        long nmi, long& nk, RView e, IView ls, RView aa,
                        IView ll, int& mode, int& ifail) = 0;

  // refactor(n,nm,a,la,aa,ll,ifail)
  virtual void refactor(SolverContext& ctx, MatrixA& A, long n, long nm,
                        RView aa, IView ll, int& ifail) = 0;

  // pivot(p,q,n,nm,a,la,e,aa,ll,ifail,info)
  virtual void pivot(SolverContext& ctx, MatrixA& A, long p, long q, long n,
                     long nm, RView e, RView aa, IView ll, int& ifail,
                     IView info) = 0;

  // fbsub(n,jmin,jmax,a,la,q,b,x,ls,aa,ll,save):  solves B.x = b
  virtual void fbsub(SolverContext& ctx, MatrixA& A, long n, long jmin,
                     long jmax, long q, RView b, RView x, IView ls, RView aa,
                     IView ll, bool save) = 0;

  // tfbsub(n,a,la,p,b,x,aa,ll,ep,save):  solves B^T.x = b
  virtual void tfbsub(SolverContext& ctx, MatrixA& A, long n, long p, RView b,
                      RView x, RView aa, IView ll, bqpd_real& ep, bool save) = 0;

  // newg():  signal the gradient changed (invalidates cached column solve)
  virtual void newg(SolverContext& ctx) = 0;
};

// Dense basis-matrix factorization (port of denseL.f). Stateless: all working
// state is in the SolverContext and the aa/ll workspace slices.
class DenseL : public Factorization {
 public:
  void start_up(SolverContext& ctx, MatrixA& A, long n, long nm, long nmi,
                long& nk, RView e, IView ls, RView aa, IView ll, int& mode,
                int& ifail) override;
  void refactor(SolverContext& ctx, MatrixA& A, long n, long nm, RView aa,
                IView ll, int& ifail) override;
  void pivot(SolverContext& ctx, MatrixA& A, long p, long q, long n, long nm,
             RView e, RView aa, IView ll, int& ifail, IView info) override;
  void fbsub(SolverContext& ctx, MatrixA& A, long n, long jmin, long jmax,
             long q, RView b, RView x, IView ls, RView aa, IView ll,
             bool save) override;
  void tfbsub(SolverContext& ctx, MatrixA& A, long n, long p, RView b, RView x,
              RView aa, IView ll, bqpd_real& ep, bool save) override;
  void newg(SolverContext& ctx) override;
};

// Sparse basis-matrix factorization (port of sparseL.f). Uses a Tarjan+spk1
// sparsity ordering and a profile/skyline (row-spike) L stored in a dynamic
// in-array heap. Its internal routines read the sparse column structure
// directly, so it needs a SparseA (not just the abstract MatrixA); the
// factorization is created with the concrete SparseA it will factor.
class SparseL : public Factorization {
 public:
  void start_up(SolverContext& ctx, MatrixA& A, long n, long nm, long nmi,
                long& nk, RView e, IView ls, RView aa, IView ll, int& mode,
                int& ifail) override;
  void refactor(SolverContext& ctx, MatrixA& A, long n, long nm, RView aa,
                IView ll, int& ifail) override;
  void pivot(SolverContext& ctx, MatrixA& A, long p, long q, long n, long nm,
             RView e, RView aa, IView ll, int& ifail, IView info) override;
  void fbsub(SolverContext& ctx, MatrixA& A, long n, long jmin, long jmax,
             long q, RView b, RView x, IView ls, RView aa, IView ll,
             bool save) override;
  void tfbsub(SolverContext& ctx, MatrixA& A, long n, long p, RView b, RView x,
              RView aa, IView ll, bqpd_real& ep, bool save) override;
  void newg(SolverContext& ctx) override;
};

} // namespace bqpd

#endif // BQPD_FACTORIZATION_HPP

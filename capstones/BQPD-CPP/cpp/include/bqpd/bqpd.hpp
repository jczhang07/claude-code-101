// BQPD-CPP: thread-safe C++ port of BQPD.
// Original: Copyright, University of Dundee (R. Fletcher), June 1996.
// This file is an AI-assisted translation / derivative work. See ../../../NOTICE.
//
// bqpd.hpp — public entry point (port of the bqpd subroutine in bqpd.f).
//
// Solves   min  c^T x + 1/2 x^T G x   s.t.  l <= [I:A]^T x <= u.
// The matrix A / linear term c are provided through `A` (MatrixA); the basis
// factorization through `F` (Factorization); the Hessian product G*x through
// ctx.gdotx. All former COMMON state lives in `ctx` (SolverContext), so calling
// bqpd() from multiple threads with independent ctx/A/F is data-race free.

#ifndef BQPD_BQPD_HPP
#define BQPD_BQPD_HPP

#include "bqpd/array_view.hpp"
#include "bqpd/config.hpp"
#include "bqpd/context.hpp"
#include "bqpd/factorization.hpp"
#include "bqpd/matrix_a.hpp"

namespace bqpd {

// Direct analogue of the Fortran bqpd(...) argument list. Scalars that the
// Fortran passes by reference and may modify (k, peq, f, ifail) are references;
// nout/iprint come from ctx. Workspaces x,bl,bu,g,r,w,e,ls,alp,lp,ws,lws are
// caller-owned (build 1-based views over std::vector storage in the driver).
void bqpd(SolverContext& ctx, MatrixA& A, Factorization& F, long n, long m,
          long& k, long kmax, RView x, RView bl, RView bu, bqpd_real& f,
          bqpd_real fmin, RView g, RView r, RView w, RView e, IView ls,
          RView alp, IView lp, long mlp, long& peq, RView ws, IView lws,
          int m0de, int& ifail, IView info);

} // namespace bqpd

#endif // BQPD_BQPD_HPP

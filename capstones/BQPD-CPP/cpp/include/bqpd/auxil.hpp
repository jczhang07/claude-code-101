// BQPD-CPP: thread-safe C++ port of BQPD.
// Original: Copyright, University of Dundee (R. Fletcher), June 1996.
// This file is an AI-assisted translation / derivative work. See ../../../NOTICE.
//
// auxil.hpp — auxiliary routines (port of auxil.f). These drive the reduced
// Hessian recursion; they call through MatrixA (A-ops), Factorization (basis
// solves), the gdotx callback (in ctx), and util. All former COMMON state
// (/noutc/,/iprintc/,/minorc/c,/epsc/) lives in SolverContext.

#ifndef BQPD_AUXIL_HPP
#define BQPD_AUXIL_HPP

#include "bqpd/array_view.hpp"
#include "bqpd/config.hpp"
#include "bqpd/context.hpp"
#include "bqpd/factorization.hpp"
#include "bqpd/matrix_a.hpp"

namespace bqpd {

void major_s(SolverContext& ctx, MatrixA& A, Factorization& F, long p, long n,
             long k, long kmax, RView aa, IView ll, RView an, RView bn, RView rh,
             RView ak, RView bk, RView ck, IView lv, RView ws, IView lws,
             long jmin, long jmax, RView w, IView ls, bqpd_real& sgs,
             long& pp, bqpd_real& smx, bqpd_real& ep);

void minor_s(SolverContext& ctx, MatrixA& A, Factorization& F, long n, long k,
             long kmax, RView aa, IView ll, RView an, RView rh, RView ak,
             RView rg, RView rs, IView lv, long jmin, long jmax, RView w,
             IView ls, bqpd_real& sg, bqpd_real& sgs);

void extend(SolverContext& ctx, long& k, long kmax, long p, RView rh, RView ak,
            RView bk, IView lv, bqpd_real sgs);

void rgup(SolverContext& ctx, long k, RView ak, RView rg, bqpd_real alpha,
          bqpd_real sgs);

void zprod(SolverContext& ctx, MatrixA& A, Factorization& F, long p, long n,
           long k, RView an, RView ak, IView lv, RView w, IView ls, RView aa,
           IView ll);

void qinv(long q, long& qv, long k, RView ak, IView lv);

void ztaq(SolverContext& ctx, MatrixA& A, Factorization& F, long q, long n,
          long k, RView an, RView ak, RView w, IView lv, RView aa, IView ll);

void reduce(SolverContext& ctx, long& k, long kmax, long p, long pv, RView rh,
            RView rg, IView lv, RView ak, RView bk, RView ck, bqpd_real& sgs,
            bool rg_up);

void revise(SolverContext& ctx, long k, long kmax, RView rh, RView rg, IView lv,
            long q, RView ak, RView bk, RView ck, bqpd_real sgs);

void hot_start(SolverContext& ctx, MatrixA& A, Factorization& F, long n, long k,
               long kmax, RView x, RView an, RView bn, RView rh, RView ak,
               IView lv, RView w, IView ls, RView aa, IView ll, RView ws,
               IView lws, bqpd_real& hstep);

} // namespace bqpd

#endif // BQPD_AUXIL_HPP

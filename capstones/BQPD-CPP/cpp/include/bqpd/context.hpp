// BQPD-CPP: thread-safe C++ port of BQPD.
// Original: Copyright, University of Dundee (R. Fletcher), June 1996.
// This file is an AI-assisted translation / derivative work. See ../../../NOTICE.
//
// context.hpp — SolverContext: the per-solve state that replaces ALL of BQPD's
// Fortran COMMON blocks. This is the entire thread-safety fix: every ported
// routine takes `SolverContext& ctx` as its first argument, so two threads that
// each own a SolverContext share no mutable state.
//
// Fields are grouped and named after the COMMON block they came from. Defaults
// (formerly `block data defaults` in bqpd.f:1229-1241) are set in reset().

#ifndef BQPD_CONTEXT_HPP
#define BQPD_CONTEXT_HPP

#include <functional>
#include <ostream>

#include "bqpd/array_view.hpp"
#include "bqpd/config.hpp"

namespace bqpd {

// gdotx callback: v := G*x  (Hessian-vector product). In Fortran this was a
// linker-resolved global; here it rides in the context. ws/lws are the user's
// front slices of the workspace (the ws(1..kk)/lws(1..ll) regions).
using GdotxFn = std::function<void(long n, RView x, RView ws, IView lws, RView v)>;

struct SolverContext {
  // ---- /epsc/  eps,tol,emin  (bqpd.f:172) --------------------------------
  bqpd_real eps;   // machine precision
  bqpd_real tol;   // target relative accuracy
  bqpd_real emin;  // steepest-edge lower bound

  // ---- /repc/  sgnf,nrep,npiv,nres  (bqpd.f:174) -------------------------
  bqpd_real sgnf;  // max allowable relative error
  int nrep;        // number of refinement repeats
  int npiv;        // min pivots to allow a repeat
  int nres;        // max unsuccessful restarts

  // ---- /refactorc/  nup,nfreq  (bqpd.f:176) ------------------------------
  int nup;    // updates since last refactorization
  int nfreq;  // max interval between refactorizations

  // ---- /alphac/  alpha,rp,pj,qqj,qqj1  (bqpd.f:177) ----------------------
  bqpd_real alpha;  // step length
  bqpd_real rp;     // scaled residual
  int pj;           // published to external routines
  int qqj;
  int qqj1;

  // ---- /vstepc/  vstep  (bqpd.f:173) -------------------------------------
  bqpd_real vstep;

  // ---- /noutc/ nout , /iprintc/ iprint  ----------------------------------
  std::ostream* nout = nullptr;  // was a Fortran unit number
  int iprint = 0;

  // ---- /wsc/  kk,ll,kkk,lll,mxws,mxlws  (bqpd.f:175) ----------------------
  long kk;     // real space reserved for user gdotx
  long ll;     // integer space reserved for user gdotx
  long kkk;    // real space used by bqpd
  long lll;    // integer space used by bqpd
  long mxws;   // total real workspace length
  long mxlws;  // total integer workspace length

  // ---- /bqpdc/  storage-map offsets set by stmap  (bqpd.f:171) -----------
  long irh1, na, na1, nb, nb1, ka1, kb1, kc1, irg1, lu1, lv, lv1, ll1;

  // ---- /mxm1c/  mxm1  (denseL.f)  ----------------------------------------
  long mxm1;

  // ---- /densec/  dense factor offset map  (denseL.f) ---------------------
  // Also holds the fields the sparse map shares by name (ns..nu1, lc..li1).
  long ns, ns1, nt, nt1, nu, nu1, mx1, lc, lc1, li, li1;

  // ---- /sparsec/  sparse factor offset map  (sparseL.f) ------------------
  // The leading ns..nu1 and lc..li1 fields above are shared; these are the
  // sparse-only additions. `ls_` is Fortran `ls` (renamed to avoid clashing
  // with the ls argument, exactly as sparseL.f does).
  long nx, nx1, np, np1, nprof;
  long lm, lm1, lp, lp1, lq, lq1, lr, lr1, ls_, ls1, lt, lt1;

  // ---- /factorc/  basis-factor state  ------------------------------------
  // Dense (denseL.f): m0,m1,mm0,mm,mp,mq.
  // Sparse (sparseL.f): m1, m2 (aka nu in some routines), mp, mq, lastr, irow.
  // Distinct fields for the sparse-only members; m1/mp/mq are shared by name.
  int m0, m1, mm0, mm, mp, mq;
  int m2, lastr, irow;  // sparse /factorc/ extras (m2 == the "nu" alias)

  // ---- /minorc/  c  (auxil.f) --------------------------------------------
  bqpd_real c;

  // ---- gdotx callback (was linker-resolved) ------------------------------
  GdotxFn gdotx;

  SolverContext() { reset(); }

  // Restore the tolerance/refactor defaults (replaces `block data defaults`,
  // bqpd.f:1235-1240). The precision-appropriate set is selected at compile
  // time, matching the Fortran single/double switch.
  void reset() {
#ifdef BQPD_SINGLE
    eps = bqpd_real(6e-8);
    tol = bqpd_real(1e-6);
    sgnf = bqpd_real(1e-1);
    nres = 3;
    nfreq = 100;
#else
    eps = bqpd_real(1111e-19);
    tol = bqpd_real(1e-12);
    sgnf = bqpd_real(1e-4);
    nres = 2;
    nfreq = 500;
#endif
    emin = bqpd_real(0);
    nrep = 2;
    npiv = 3;
    nup = 0;
  }
};

} // namespace bqpd

#endif // BQPD_CONTEXT_HPP

// BQPD-CPP: thread-safe C++ port of BQPD.
// Original: Copyright, University of Dundee (R. Fletcher), June 1996.
// This file is an AI-assisted translation / derivative work. See ../../NOTICE.
//
// auxil.cpp — port of auxil.f (auxiliary reduced-Hessian routines). Ported
// line-for-line. The debug-only routine checkrh is omitted (it only prints
// diagnostics and is never called in a solve). /minorc/c lives in ctx.c.

#include "bqpd/auxil.hpp"
#include "bqpd/util.hpp"

#include <cmath>

namespace bqpd {

// subroutine major_s(p,n,k,kmax,a,la,aa,ll,an,bn,rh,ak,bk,ck,lv,
//   ws,lws,jmin,jmax,w,ls,sgs,pp,smx,ep)
void major_s(SolverContext& ctx, MatrixA& A, Factorization& F, long p, long n,
             long k, long kmax, RView aa, IView ll, RView an, RView bn, RView rh,
             RView ak, RView bk, RView ck, IView lv, RView ws, IView lws,
             long jmin, long jmax, RView w, IView ls, bqpd_real& sgs, long& pp,
             bqpd_real& smx, bqpd_real& ep) {
  F.tfbsub(ctx, A, n, p, an, an, aa, ll, ep, true);
  // compute  s = Y.e_p - Z.M^(-1).Zt.G.Y.e_p  in an
  for (long i = 1; i <= n; ++i) w(i) = an(i);
  if (kmax > 0) {
    linf(n, an, smx, pp);
    ctx.gdotx(n, an, ws, lws, bn);
    sgs = scpr(bqpd_real(0), an, bn, n);
    if (k > 0) {
      ztaq(ctx, A, F, 0, n, k, bn, bk, w, lv, aa, ll);
      // compute  R^(-T).Zt.G.Y.e_p  in ak
      for (long i = 1; i <= k; ++i) ak(i) = bk(i);
      long kk;
      rtsol(k, kk, kmax, rh, ak);
      for (long i = 1; i <= k; ++i) ck(i) = ak(i);
      rsol(k, kk, kmax, rh, ck);
      zprod(ctx, A, F, p, n, k, w, ck, lv, w, ls, aa, ll);
      bk(k + 1) = sgs;
      sgs = -scpr(-sgs, ak, ak, k);
    }
  } else {
    sgs = bqpd_real(0);
  }
  // form At.s
  for (long j = jmin; j <= jmax; ++j) {
    long i = std::abs(ls(j));
    if (i > n) {
      w(i) = A.aiscpr(n, i - n, w, bqpd_real(0));
    }
  }
}

// subroutine minor_s(n,k,kmax,a,la,aa,ll,an,rh,ak,rg,rs,lv,
//   jmin,jmax,w,ls,sg,sgs)
void minor_s(SolverContext& ctx, MatrixA& A, Factorization& F, long n, long k,
             long kmax, RView aa, IView ll, RView an, RView rh, RView ak,
             RView rg, RView rs, IView lv, long jmin, long jmax, RView w,
             IView ls, bqpd_real& sg, bqpd_real& sgs) {
  if (sgs > bqpd_real(0)) {
    for (long i = 1; i <= k; ++i) rs(i) = rg(i);
    long kk;
    rtsol(k, kk, kmax, rh, rs);
    sgs = scpr(bqpd_real(0), rs, rs, k);
    sg = sgs;
    if (sgs == bqpd_real(0)) return;
    rsol(k, kk, kmax, rh, rs);
  } else {
    for (long i = 1; i <= k; ++i) rs(i) = ak(i);
    long kk;
    rtsol(k, kk, kmax, rh, rs);
    sgs = scpr(bqpd_real(0), rs, rs, k);
    ctx.c = std::min(bqpd_real(1) - sgs, bqpd_real(0));
    sgs = sgs * ctx.c;
    rsol(k, kk, kmax, rh, rs);
    sg = scpr(bqpd_real(0), rs, rg, k);
    if (sg < bqpd_real(0)) {
      for (long i = 1; i <= k; ++i) rs(i) = -rs(i);
      sg = -sg;
      ctx.c = -ctx.c;
    }
  }
  zprod(ctx, A, F, 0, n, k, an, rs, lv, w, ls, aa, ll);
  // form At.s
  for (long j = jmin; j <= jmax; ++j) {
    long i = std::abs(ls(j));
    if (i > n) {
      w(i) = A.aiscpr(n, i - n, an, bqpd_real(0));
    } else {
      w(i) = an(i);
    }
  }
}

// subroutine extend(k,kmax,p,rh,ak,bk,lv,sgs)
void extend(SolverContext& ctx, long& k, long kmax, long p, RView rh, RView ak,
            RView bk, IView lv, bqpd_real sgs) {
  long kp = k + 1;
  lv(kp) = static_cast<int>(p);
  long ij = kp;
  if (sgs > bqpd_real(0)) {
    for (long i = 1; i <= k; ++i) {
      rh(ij) = ak(i);
      ij = ij + kmax - i;
    }
    rh(ij) = std::sqrt(sgs);
  } else {
    bqpd_real u = bk(kp);
    bqpd_real bsq = std::max(
        ctx.tol, scpr(bqpd_real(0), bk, bk, k) / (rh(1) * rh(1)) + std::abs(u));
    bqpd_real b = std::sqrt(bsq);
    bqpd_real c = bqpd_real(1) / (b + std::sqrt(bsq - u));
    bqpd_real a = c * u - b;
    for (long i = 1; i <= k; ++i) {
      bk(i) = c * bk(i);
      ak(i) = bk(i);
      rh(ij) = bqpd_real(0);
      ij = ij + kmax - i;
    }
    ak(kp) = a;
    bk(kp) = b;
    ij = 1;
    for (long i = 1; i <= k; ++i) {
      bqpd_real cs, sn;
      angle(rh(ij), bk(i), cs, sn);
      ij = ij + 1;
      rot(kp - i, rh + (ij - 1), bk + (i + 1 - 1), cs, sn);
      ij = ij + kmax - i;
    }
    rh(ij) = bk(kp);
  }
  k = kp;
}

// subroutine rgup(k,ak,rg,alpha,sgs)
void rgup(SolverContext& ctx, long k, RView ak, RView rg, bqpd_real alpha,
          bqpd_real sgs) {
  if (sgs > bqpd_real(0)) {
    ctx.c = bqpd_real(1) - alpha;
    for (long i = 1; i <= k; ++i) rg(i) = rg(i) * ctx.c;
  } else {
    mysaxpy(-alpha * ctx.c, ak, rg, k);
  }
}

// subroutine zprod(p,n,k,a,la,an,ak,lv,w,ls,aa,ll)
void zprod(SolverContext& ctx, MatrixA& A, Factorization& F, long p, long n,
           long k, RView an, RView ak, IView lv, RView w, IView ls, RView aa,
           IView ll) {
  for (long i = 1; i <= n - k; ++i) w(std::abs(ls(i))) = bqpd_real(0);
  if (p > 0) w(p) = bqpd_real(1);
  for (long i = 1; i <= k; ++i) w(lv(i)) = -ak(i);
  bqpd_real ep;
  F.tfbsub(ctx, A, n, 0, w, an, aa, ll, ep, false);
}

// subroutine qinv(q,qv,k,ak,lv)
void qinv(long q, long& qv, long k, RView ak, IView lv) {
  // look for q in V-list
  for (long i = 1; i <= k; ++i) {
    if (q == lv(i)) {
      for (long j = 1; j <= k; ++j) ak(j) = bqpd_real(0);
      qv = i;
      ak(qv) = bqpd_real(1);
      return;
    }
  }
  qv = 0;
}

// subroutine ztaq(q,n,k,a,la,an,ak,w,lv,aa,ll)
void ztaq(SolverContext& ctx, MatrixA& A, Factorization& F, long q, long n,
          long k, RView an, RView ak, RView w, IView lv, RView aa, IView ll) {
  F.fbsub(ctx, A, n, 1, k, q, an, w, lv, aa, ll, false);
  for (long i = 1; i <= k; ++i) ak(i) = w(lv(i));
}

// subroutine reduce(k,kmax,p,pv,rh,rg,lv,ak,bk,ck,sgs,rg_up)
void reduce(SolverContext& /*ctx*/, long& k, long kmax, long p, long pv,
            RView rh, RView rg, IView lv, RView ak, RView bk, RView ck,
            bqpd_real& sgs, bool rg_up) {
  // remove column pv from V and update reduced Hessian factors
  long ij = pv;
  for (long i = 1; i <= pv; ++i) {
    ck(i) = rh(ij);
    rshift(rh + (ij - 1), k - pv, 1);
    ij = ij + kmax - i;
  }
  long kk = ij - kmax + pv;
  long kmx1 = kmax + 1;
  ij = ij + 1;
  bqpd_real za = ak(pv);
  bqpd_real zb = bk(pv);
  bqpd_real zr = rg(pv);
  for (long i = pv + 1; i <= k; ++i) {
    ck(i) = rh(ij);
    rshift(rh + (ij - 1), k - i, 1);
    long im = i - 1;
    ak(im) = ak(i);
    bk(im) = bk(i);
    rg(im) = rg(i);
    lv(im) = lv(i);
    ij = ij + kmx1 - i;
  }
  k = k - 1;
  if (k == 0) return;
  // return to triangular form
  if (p != 0) {
    brots(k, kmax, pv, kk, rh, ck);
    mysaxpy(-ck(1) / zb, bk, rh, k);
    frots(k, k, kmax, rh, ck);
    if (sgs <= bqpd_real(0)) mysaxpy(-za / zb, bk, ak, k);
  } else {
    frots(k - pv + 1, k - pv + 1, kmax - pv + 1, rh + (kk - 1), ck + (pv - 1));
  }
  if (rg_up) mysaxpy(-zr / zb, bk, rg, k);
  if (sgs <= bqpd_real(0)) {
    // check if negative part can be removed
    for (long i = 1; i <= k; ++i) bk(i) = ak(i);
    long kk2;
    rtsol(k, kk2, kmax, rh, bk);
    sgs = -scpr(bqpd_real(-1), bk, bk, k);
    if (sgs > bqpd_real(0)) {
      brots(k, kmax, k, kk2, rh, bk);
      sgs = std::sqrt(sgs);
      for (long i = 1; i <= k; ++i) rh(i) = rh(i) * sgs;
      frots(k, k - 1, kmax, rh, bk);
    }
  }
}

// subroutine revise(k,kmax,rh,rg,lv,q,ak,bk,ck,sgs)
void revise(SolverContext& /*ctx*/, long k, long kmax, RView rh, RView rg,
            IView lv, long q, RView ak, RView bk, RView ck, bqpd_real sgs) {
  bqpd_real smx = bk(k);
  lv(k) = static_cast<int>(q);
  long km = k - 1;
  long ij = k;
  for (long i = 1; i <= k; ++i) {
    ck(i) = rh(ij) / smx;
    rh(ij) = bqpd_real(0);
    ij = ij + kmax - i;
  }
  ij = ij - kmax + k;
  brots(km, kmax, k, ij, rh, ck);
  mysaxpy(-ck(1), bk, rh, km);
  rh(k) = ck(1);
  frots(k, km, kmax, rh, ck);
  if (sgs <= bqpd_real(0)) {
    ak(k) = ak(k) / smx;
    mysaxpy(-ak(k), bk, ak, km);
  }
  rg(k) = rg(k) / smx;
  mysaxpy(-rg(k), bk, rg, km);
}

// subroutine hot_start(n,k,kmax,a,la,x,an,bn,rh,ak,lv,w,ls,aa,ll,ws,lws,hstep)
void hot_start(SolverContext& ctx, MatrixA& A, Factorization& F, long n, long k,
               long kmax, RView x, RView an, RView bn, RView rh, RView ak,
               IView lv, RView w, IView ls, RView aa, IView ll, RView ws,
               IView lws, bqpd_real& hstep) {
  ctx.gdotx(n, x, ws, lws, an);
  A.saipy(bqpd_real(1), 0, an, n);
  ztaq(ctx, A, F, 0, n, k, an, ak, w, lv, aa, ll);
  long kk;
  rtsol(k, kk, kmax, rh, ak);
  rsol(k, kk, kmax, rh, ak);
  zprod(ctx, A, F, 0, n, k, an, ak, lv, w, ls, aa, ll);
  for (long j = 1; j <= n - k; ++j) {
    long i = std::abs(ls(j));
    if (i <= n) an(i) = bqpd_real(0);
  }
  hstep = std::sqrt(scpr(bqpd_real(0), an, an, n));
  if (ctx.iprint >= 1 && ctx.nout)
    *ctx.nout << " norm of horizontal step = " << hstep << "\n";
  for (long i = 1; i <= n; ++i) {
    bn(i) = x(i);
    x(i) = x(i) + an(i);
  }
}

} // namespace bqpd

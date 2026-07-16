// BQPD-CPP: thread-safe C++ port of BQPD.
// Original: Copyright, University of Dundee (R. Fletcher), June 1996.
// This file is an AI-assisted translation / derivative work. See ../../NOTICE.
//
// dense_l.cpp — port of denseL.f (dense basis-matrix factors, L-Implicit-U via
// the Fletcher-Matthews update). Ported line-for-line; Fortran 1-based indexing,
// column-major access, and the moving-centre packed triangle are preserved.
//
// All former COMMON state lives in SolverContext (ctx). The `stop` malfunction
// paths become exceptions (a library must not kill the process). Fortran array
// slices `aa(k)` are written `at(aa,k)` (a 1-based view whose (1) == aa(k)).

#include "bqpd/factorization.hpp"
#include "bqpd/util.hpp"

#include <cmath>
#include <stdexcept>
#include <string>

namespace bqpd {
namespace {

// A 1-based view whose element (1) equals v(k): models Fortran passing aa(k).
inline RView at(RView v, long k) { return v + (k - 1); }
inline IView at(IView v, long k) { return v + (k - 1); }

[[noreturn]] void fatal(SolverContext& ctx, const std::string& msg) {
  if (ctx.nout) *ctx.nout << msg << "\n";
  throw std::runtime_error("bqpd(dense_l): " + msg);
}

void warn(SolverContext& ctx, const std::string& msg) {
  if (ctx.nout) *ctx.nout << msg << "\n";
}

// ---- forward declarations of the internal routines ------------------------
void re_factor(SolverContext& ctx, MatrixA& A, long n, long nm, RView T,
               RView sn, RView tn, IView lr, IView lc, IView li);
void check_L(SolverContext& ctx, long n, RView T, int& ifail);
void aqsol(SolverContext& ctx, MatrixA& A, long n, long q, RView b, RView tn,
           RView xm, RView T, IView lr, IView lc, IView li);
void eptsol(SolverContext& ctx, MatrixA& A, long n, long p, RView b, RView T,
            RView sn, RView tn, IView lr, IView lc, IView li);
void c_flma(SolverContext& ctx, MatrixA& A, long n, long q, RView T, IView lr,
            IView lc, IView li);
void r_flma(SolverContext& ctx, MatrixA& A, long n, long p, RView T, IView lr,
            IView lc, IView li);
void permop(RView v1, RView v2, bqpd_real r, bqpd_real s, long n);

// ===========================================================================
//  Internal routines (denseL.f lines 581-1046)
// ===========================================================================

// subroutine re_factor(n,nm,a,la,T,sn,tn,lr,lc,li)
void re_factor(SolverContext& ctx, MatrixA& A, long n, long /*nm*/, RView T,
               RView sn, RView tn, IView lr, IView lc, IView li) {
  ctx.nup = 0;
  if (ctx.m1 == 0) return;
  ctx.m0 = static_cast<int>((ctx.mxm1 - ctx.m1) / 2);
  ctx.mm0 = static_cast<int>((long)ctx.m0 * (ctx.m0 + 1) / 2);
  for (long i = 1; i <= ctx.m1; ++i) sn(i) = bqpd_real(0);
  ctx.mm = ctx.mm0;
  long i;
  for (i = 1; i <= ctx.m1 - 1; ++i) {
    ctx.mm = ctx.mm + ctx.m0 + i;
    long im = i - 1;
    long i1 = ctx.mm - im;
    long q = lc(i) - n;
    if (q <= 0) fatal(ctx, "malfunction in re_factor");
    // form L.a_q
    A.iscatter(q, li, sn, n);
    long jj = ctx.mm;
    long j1 = i1;
    for (long j = i; j <= ctx.m1; ++j) {
      tn(j) = scpr(sn(j), at(T, j1), sn, im);
      j1 = jj + ctx.m0 + 1;
      jj = j1 + j;
    }
    A.iunscatter(q, li, sn, n);
    bqpd_real z;
    long iz;
    linf(ctx.m1 - im, at(tn, i), z, iz);
    if (iz > 1) {
      // pivot interchange
      iz = iz - 1;
      vexch(at(T, i1), at(T, i1 + iz * (ctx.m0 + i) + iz * (iz - 1) / 2), im);
      iz = iz + i;
      rexch(tn(i), tn(iz));
      li(lr(i)) = static_cast<int>(iz);
      { int a_ = lr(i), b_ = lr(iz); iexch(a_, b_); lr(i) = a_; lr(iz) = b_; }
      li(lr(i)) = static_cast<int>(i);
    }
    if (tn(i) == bqpd_real(0)) tn(i) = ctx.eps;
    // update L
    j1 = i1 + ctx.m0 + i;
    bqpd_real zz = -tn(i);
    for (long j = i + 1; j <= ctx.m1; ++j) {
      bqpd_real zval = tn(j) / zz;
      mysaxpy(zval, at(T, i1), at(T, j1), i - 1);
      T(j1 + im) = zval;
      j1 = j1 + ctx.m0 + j;
    }
    T(ctx.mm) = -zz;
  }
  ctx.mm = ctx.mm + ctx.m0 + ctx.m1;
  long q = lc(i) - n;
  if (q <= 0) fatal(ctx, "malfunction in re_factor");
  A.iscatter(q, li, sn, n);
  T(ctx.mm) = scpr(sn(ctx.m1), at(T, ctx.mm - ctx.m1 + 1), sn, ctx.m1 - 1);
  if (T(ctx.mm) == bqpd_real(0)) T(ctx.mm) = ctx.eps;
  ctx.mp = -1;
  ctx.mq = -1;
}

// subroutine check_L(n,T,ifail)
void check_L(SolverContext& ctx, long /*n*/, RView T, int& ifail) {
  ifail = 1;
  long kk = ctx.mm0;
  for (long k = 1; k <= ctx.m1; ++k) {
    kk = kk + ctx.m0 + k;
    if (std::abs(T(kk)) <= ctx.tol) return;
  }
  ifail = 0;
}

// subroutine aqsol(n,a,la,q,b,tn,xm,T,lr,lc,li)   solves with B (columns)
void aqsol(SolverContext& ctx, MatrixA& A, long n, long q, RView b, RView tn,
           RView xm, RView T, IView lr, IView lc, IView li) {
  if (q > 0) {
    for (long i = 1; i <= n; ++i) tn(i) = bqpd_real(0);
    if (q <= n) {
      tn(li(q)) = bqpd_real(1);
    } else {
      A.iscatter(q - n, li, tn, n);
    }
  } else if (q == 0) {
    for (long i = 1; i <= n; ++i) tn(li(i)) = b(i);
  }
  long ii = ctx.mm;
  for (long i = ctx.m1; i >= 1; --i) {
    xm(i) = (scpr(tn(i), at(T, ii - i + 1), tn, i - 1)) / T(ii);
    A.isaipy(-xm(i), lc(i) - n, tn, n, lr, li);
    ii = ii - ctx.m0 - i;
  }
  for (long i = 1; i <= ctx.m1; ++i) tn(i) = xm(i);
}

// subroutine eptsol(n,a,la,p,b,T,sn,tn,lr,lc,li)   solves with B^T
void eptsol(SolverContext& ctx, MatrixA& A, long n, long p, RView b, RView T,
            RView sn, RView tn, IView lr, IView lc, IView li) {
  if (p > n) {
    long pr = li(p);
    if (pr <= 0) fatal(ctx, "malfunction detected in eptsol");
    if (pr != ctx.m1) {
      bqpd_real z = tn(pr);
      rshift(at(tn, pr), ctx.m1 - pr, 1);
      tn(ctx.m1) = z;
      c_flma(ctx, A, n, p, T, lr, lc, li);
      ctx.m1 = ctx.m1 + 1;
      ctx.mm = ctx.mm + ctx.m0 + ctx.m1;
      li(p) = ctx.m1;
      lc(ctx.m1) = static_cast<int>(p);
      T(ctx.mm) = bqpd_real(1);
      T(ctx.mm) = A.aiscpri1(n, p - n, at(T, ctx.mm - ctx.m1 + 1), bqpd_real(0),
                             lr, li, ctx.m1);
      if (T(ctx.mm) == bqpd_real(0)) T(ctx.mm) = ctx.eps;
    }
    long ii = ctx.mm - ctx.m1;
    bqpd_real z = bqpd_real(1) / T(ctx.mm);
    for (long i = 1; i <= ctx.m1 - 1; ++i) sn(i) = T(ii + i) * z;
    sn(ctx.m1) = z;
    for (long i = ctx.m1 + 1; i <= n; ++i) sn(i) = bqpd_real(0);
  } else {
    long ii = ctx.m0 + ctx.mm0;
    long ij = 1;  // (unused on i=1: mysaxpy has n=0 there)
    if (p == 0) {
      for (long i = 1; i <= ctx.m1; ++i) sn(i) = bqpd_real(0);
      for (long i = ctx.m1 + 1; i <= n; ++i) sn(i) = b(lr(i));
      for (long i = 1; i <= ctx.m1; ++i) {
        ii = ii + i;
        long j = lc(i);
        sn(i) = -A.aiscpri(n, j - n, sn, -b(j), lr, li) / T(ii);
        mysaxpy(sn(i), at(T, ij), sn, i - 1);
        ii = ii + ctx.m0;
        ij = ii + 1;
      }
    } else {
      long pr = li(p);
      if (pr <= ctx.m1) fatal(ctx, "malfunction detected in eptsol");
      long m1p = ctx.m1 + 1;
      { int a_ = lr(pr), b_ = lr(m1p); iexch(a_, b_); lr(pr) = a_; lr(m1p) = b_; }
      { int a_ = li(lr(pr)), b_ = li(lr(m1p)); iexch(a_, b_);
        li(lr(pr)) = a_; li(lr(m1p)) = b_; }
      rexch(tn(pr), tn(m1p));
      for (long i = 1; i <= n; ++i) sn(i) = bqpd_real(0);
      sn(m1p) = bqpd_real(1);
      for (long i = 1; i <= ctx.m1; ++i) {
        ii = ii + i;
        sn(i) = -A.aiscpri(n, lc(i) - n, sn, bqpd_real(0), lr, li) / T(ii);
        mysaxpy(sn(i), at(T, ij), sn, i - 1);
        ii = ii + ctx.m0;
        ij = ii + 1;
      }
    }
  }
}

// subroutine c_flma(n,a,la,q,T,lr,lc,li)   Fletcher-Matthews column update
void c_flma(SolverContext& ctx, MatrixA& A, long n, long q, RView T, IView lr,
            IView lc, IView li) {
  long qc = li(q);
  if (q > n) {
    if (qc <= 0) fatal(ctx, "malfunction detected in c_flma");
    ishift(at(lc, qc), ctx.m1 - qc, 1);
    for (long j = qc; j <= ctx.m1 - 1; ++j) li(lc(j)) = static_cast<int>(j);
    li(q) = 0;
    ctx.mm = ctx.mm - ctx.m1 - ctx.m0;
    ctx.m1 = ctx.m1 - 1;
  } else {
    if (qc <= ctx.m1) fatal(ctx, "malfunction detected in c_flma");
    { int a_ = lr(qc), b_ = lr(ctx.m1 + 1); iexch(a_, b_);
      lr(qc) = a_; lr(ctx.m1 + 1) = b_; }
    { int a_ = li(lr(qc)), b_ = li(lr(ctx.m1 + 1)); iexch(a_, b_);
      li(lr(qc)) = a_; li(lr(ctx.m1 + 1)) = b_; }
    ishift(at(lr, 2), ctx.m1, -1);
    lr(1) = static_cast<int>(q);
    for (long i = 1; i <= ctx.m1 + 1; ++i) li(lr(i)) = static_cast<int>(i);
    if (ctx.m0 == 0) {
      // re-centre triangle
      ctx.m0 = static_cast<int>((ctx.mxm1 + 1 - ctx.m1) / 2);
      ctx.mm0 = static_cast<int>((long)ctx.m0 * (ctx.m0 + 1) / 2);
      long ii = ctx.mm;
      ctx.mm = (long)(ctx.m0 + ctx.m1) * (ctx.m0 + ctx.m1 + 1) / 2;
      ii = ii - ctx.mm;
      long ij = ctx.mm + ctx.m0 + 1;
      for (long i = ctx.m1; i >= 1; --i) {
        ij = ij - ctx.m0 - i;
        rshift(at(T, ij), i, ii);
        ii = ii + ctx.m0;
      }
    }
    ctx.mm = ctx.mm - ctx.m0 - ctx.m1;
    ctx.m0 = ctx.m0 - 1;
    for (long i = 1; i <= ctx.m1; ++i) {
      ctx.mm0 = ctx.mm0 + ctx.m0 + i;
      T(ctx.mm0) = bqpd_real(0);
    }
    ctx.mm0 = static_cast<int>((long)ctx.m0 * (ctx.m0 + 1) / 2);
    qc = 1;
  }
  long iswap = 0;
  long ii = (qc + ctx.m0) * (qc + ctx.m0 + 1) / 2;
  for (long i = qc; i <= ctx.m1; ++i) {
    long im = i + ctx.m0;
    long ii1 = ii + ctx.m0 + 1;
    long iip = ii1 + i;
    T(ii) = bqpd_real(1);
    bqpd_real u21 = T(iip);
    bqpd_real u11 =
        A.aiscpri1(n, lc(i) - n, at(T, ii1 - im), bqpd_real(0), lr, li, i);
    long ij = ii + im - iswap;
    accum_t l21 = T(ij);
    if (std::abs(l21) <= ctx.eps) l21 = 0.0;
    if (iswap > 0) rshift(at(T, ij), iswap, 1);
    // l21 is accum_t (Fortran `double precision l21`): the product and
    // subtraction accumulate in double, then narrow on assignment to del.
    bqpd_real del = static_cast<bqpd_real>(u21 - l21 * u11);
    if (std::abs(del) <=
        std::abs(u11) * std::max(bqpd_real(1),
                                 std::abs(static_cast<bqpd_real>(l21)))) {
      if (u11 == bqpd_real(0)) u11 = ctx.eps;
      bqpd_real r = -u21 / u11;
      if (std::abs(r) <= ctx.eps) r = bqpd_real(0);
      mysaxpy(r, at(T, ii1 - im), at(T, ii1), i - 1);
      T(ii) = u11;
      T(ii + im) = static_cast<bqpd_real>(l21) + r;
      if (iswap > 0) {
        for (long j = im + 1; j <= ctx.m0 + ctx.m1; ++j) {
          ij = ij + j;
          bqpd_real rr = T(ij);
          rshift(at(T, ij), iswap, 1);
          T(ij + iswap) = rr;
        }
      }
      iswap = 0;
    } else {
      bqpd_real r = -u11 / del;
      if (std::abs(r) <= ctx.eps) r = bqpd_real(0);
      permop(at(T, ii1 - im), at(T, ii1), r, -static_cast<bqpd_real>(l21),
             i - 1);
      T(ii) = del;
      T(ii + im) = r;
      { int a_ = lr(i), b_ = lr(i + 1); iexch(a_, b_); lr(i) = a_; lr(i + 1) = b_; }
      { int a_ = li(lr(i)), b_ = li(lr(i + 1)); iexch(a_, b_);
        li(lr(i)) = a_; li(lr(i + 1)) = b_; }
      iswap = iswap + 1;
    }
    ii = iip;
  }
}

// subroutine r_flma(n,a,la,p,T,lr,lc,li)   Fletcher-Matthews row update
void r_flma(SolverContext& ctx, MatrixA& A, long n, long p, RView T, IView lr,
            IView lc, IView li) {
  long pr = li(p);
  if (pr > ctx.m1) {
    if (pr == ctx.m1 + 1) return;
    fatal(ctx, "malfunction detected in r_flma");
  }
  long ii = (pr + ctx.m0) * (pr + ctx.m0 + 1) / 2;
  bqpd_real u11 = T(ii);
  T(ii) = bqpd_real(1);
  long ip = ii;
  for (long i = pr; i <= ctx.m1 - 1; ++i) {
    long im = i + ctx.m0;
    long ii1 = ii + ctx.m0 + 1;
    long iip = ii1 + i;
    bqpd_real u22 = T(iip);
    accum_t l11 = -T(ip + im) / T(ip);
    if (std::abs(l11) <= ctx.eps) l11 = 0.0;
    bqpd_real u12 =
        A.aiscpri1(n, lc(i + 1) - n, at(T, ii1 - im), bqpd_real(0), lr, li, i);
    // l11 is accum_t (Fortran `double precision l11`): accumulate in double.
    bqpd_real del = static_cast<bqpd_real>(l11 * u12 + u22);
    if (std::abs(del) <= std::abs(static_cast<bqpd_real>(l11)) *
                             std::max(std::abs(u11), std::abs(u12))) {
      saxpyx(static_cast<bqpd_real>(l11), at(T, ii1 - im), at(T, ii1), i);
      u11 = static_cast<bqpd_real>(l11) * u11;
      if (u11 == bqpd_real(0)) u11 = ctx.eps;
      T(iip) = bqpd_real(1);
    } else {
      bqpd_real r = -u12 / del;
      if (std::abs(r) <= ctx.eps) r = bqpd_real(0);
      permop(at(T, ii1 - im), at(T, ii1), r, static_cast<bqpd_real>(l11), i);
      { int a_ = lc(i), b_ = lc(i + 1); iexch(a_, b_); lc(i) = a_; lc(i + 1) = b_; }
      { int a_ = li(lc(i)), b_ = li(lc(i + 1)); iexch(a_, b_);
        li(lc(i)) = a_; li(lc(i + 1)) = b_; }
      T(iip) = r;
      u22 = u11 * u22 / del;
      u11 = del;
    }
    rshift(at(T, ip), i - pr, 1);
    T(ii) = u11;
    u11 = u22;
    ip = ip + im;
    ii = iip;
  }
  ishift(at(lr, pr), ctx.m1 - pr + 1, 1);
  lr(ctx.m1 + 1) = static_cast<int>(p);
  for (long j = pr; j <= ctx.m1 + 1; ++j) li(lr(j)) = static_cast<int>(j);
  accum_t l11 = -T(ip + ctx.m0 + ctx.m1) / T(ip);
  saxpyx(static_cast<bqpd_real>(l11), at(T, ctx.mm - ctx.m1 + 1),
         at(T, ctx.mm + ctx.m0 + 1), ctx.m1);
  rshift(at(T, ip), ctx.m1 - pr, 1);
  T(ctx.mm) = static_cast<bqpd_real>(l11) * u11;
  if (T(ctx.mm) == bqpd_real(0)) T(ctx.mm) = ctx.eps;
}

// subroutine permop(v1,v2,r,s,n)
void permop(RView v1, RView v2, bqpd_real r, bqpd_real s, long n) {
  if (s == bqpd_real(0)) {
    if (r == bqpd_real(0)) {
      vexch(v1, v2, n);
    } else {
      for (long i = 1; i <= n; ++i) {
        bqpd_real z = v2(i);
        v2(i) = v1(i) + r * z;
        v1(i) = z;
      }
    }
  } else {
    if (r == bqpd_real(0)) {
      for (long i = 1; i <= n; ++i) {
        bqpd_real z = v1(i);
        v1(i) = v2(i) + s * z;
        v2(i) = z;
      }
    } else {
      for (long i = 1; i <= n; ++i) {
        bqpd_real z = v1(i);
        v1(i) = v2(i) + s * z;
        v2(i) = z + r * v1(i);
      }
    }
  }
}

} // namespace

// ===========================================================================
//  Public interface (denseL.f lines 56-577)
// ===========================================================================

// subroutine start_up(n,nm,nmi,a,la,nk,e,ls,aa,ll,mode,ifail)
void DenseL::start_up(SolverContext& ctx, MatrixA& A, long n, long nm, long nmi,
                      long& nk, RView e, IView ls, RView aa, IView ll,
                      int& mode, int& ifail) {
  if (ctx.mxm1 <= 0) {
    warn(ctx, "mxm1 is not set correctly");
    ifail = 4;
    return;
  }
  // temporary: total workspace required (ns/nt reused as offsets below)
  ctx.ns = ctx.kk + ctx.kkk + ctx.mxm1 * (ctx.mxm1 + 1) / 2 + 3 * n + ctx.mxm1;
  ctx.nt = ctx.ll + ctx.lll + n + ctx.mxm1 + nmi;
  if (ctx.ns > ctx.mxws || ctx.nt > ctx.mxlws) {
    warn(ctx, "not enough real (ws) or integer (lws) workspace");
    ifail = 7;
    return;
  }
  // set storage map for dense factors (/densec/)
  ctx.ns = ctx.mxm1 * (ctx.mxm1 + 1) / 2;
  ctx.ns1 = ctx.ns + 1;
  ctx.nt = ctx.ns + n;
  ctx.nt1 = ctx.nt + 1;
  ctx.nu = ctx.nt + n;
  ctx.nu1 = ctx.nu + 1;
  ctx.mx1 = ctx.nu1 + n;
  ctx.lc = n;
  ctx.lc1 = ctx.lc + 1;
  ctx.li = ctx.lc + ctx.mxm1;
  ctx.li1 = ctx.li + 1;

  if (mode >= 3) {
    re_factor(ctx, A, n, nm, aa, at(aa, ctx.ns1), at(aa, ctx.nt1), ll,
              at(ll, ctx.lc1), at(ll, ctx.li1));
    check_L(ctx, n, aa, ifail);
    if (ifail == 1) {
      mode = 2;
      goto cold_start;
    }
    if (nk == n) return;
    // reset ls from e
    for (long j = 1; j <= nk; ++j) {
      long i = -ls(j);
      if (i > 0) e(i) = -e(i);
    }
    {
      long j = 0;
      nk = nmi;
      for (long i = 1; i <= nmi; ++i) {
        if (e(i) != bqpd_real(0)) {
          j = j + 1;
          if (e(i) > bqpd_real(0)) {
            ls(j) = static_cast<int>(i);
          } else {
            ls(j) = static_cast<int>(-i);
            e(i) = -e(i);
          }
        } else {
          ls(nk) = static_cast<int>(i);
          nk = nk - 1;
        }
      }
      if (j != n) fatal(ctx, "malfunction in reset sequence in start_up");
    }
    ifail = 0;
    return;
  }

cold_start:
  if (ctx.emin == bqpd_real(0)) {
    // set a lower bound on e(i)
    ctx.emin = bqpd_real(1);
    for (long i = 1; i <= nmi - n; ++i)
      ctx.emin = std::max(ctx.emin, A.ailen(n, i));
    ctx.emin = bqpd_real(1) / ctx.emin;
  }
  for (long i = 1; i <= n; ++i) {
    e(i) = bqpd_real(1);
    ll(i) = static_cast<int>(i);
  }
  for (long i = n + 1; i <= nmi; ++i) {
    e(i) = bqpd_real(0);
    ll(ctx.li + i) = 0;
  }
  // shift designated bounds to end
  long nn = n;
  for (long j = nk; j >= 1; --j) {
    long i = std::abs(ls(j));
    if (i == 0 || i > nmi) {
      warn(ctx, "ls(j) is zero, or greater in modulus than n+m");
      ifail = 4;
      return;
    }
    if (i <= n) {
      ls(j) = ls(nk);
      nk = nk - 1;
      { int a_ = ll(nn), b_ = ll(i); iexch(a_, b_); ll(nn) = a_; ll(i) = b_; }
      nn = nn - 1;
    }
  }
  for (long i = 1; i <= n; ++i) ll(ctx.li + ll(i)) = static_cast<int>(i);
  ctx.m0 = static_cast<int>(std::max(ctx.mxm1 - nk, (long)0) / 2);
  ctx.mm0 = static_cast<int>((long)ctx.m0 * (ctx.m0 + 1) / 2);
  ctx.m1 = 0;
  ctx.mm = ctx.mm0;
  {
    long j = 1;
    // label 2: extend-factors loop
  L2:
    if (j > nk) goto L3;
    {
      long q = std::abs(ls(j));
      // extend factors
      aqsol(ctx, A, n, q, RView{}, at(aa, ctx.nt1), at(aa, ctx.mx1), aa, ll,
            at(ll, ctx.lc1), at(ll, ctx.li1));
      long m1p = ctx.m1 + 1;
      bqpd_real z;
      long iz;
      linf(nn - ctx.m1, at(aa, ctx.nt + m1p), z, iz);
      iz = iz + ctx.m1;
      if (z <= ctx.tol) {
        nk = nk - 1;
        for (long ij = j; ij <= nk; ++ij) ls(ij) = ls(ij + 1);
        goto L2;
      }
      if (m1p > ctx.mxm1) {
        warn(ctx, "mxm1 is insufficient");
        ifail = 7;
        return;
      }
      if (iz > m1p) {
        // pivot interchange
        ll(ctx.li + ll(m1p)) = static_cast<int>(iz);
        { int a_ = ll(m1p), b_ = ll(iz); iexch(a_, b_); ll(m1p) = a_; ll(iz) = b_; }
        rexch(aa(ctx.nt + m1p), aa(ctx.nt + iz));
        ll(ctx.li + ll(m1p)) = static_cast<int>(m1p);
      }
      long p = ll(m1p);
      bqpd_real tp = aa(ctx.nt + m1p);
      eptsol(ctx, A, n, p, RView{}, aa, at(aa, ctx.ns1), at(aa, ctx.nt1), ll,
             at(ll, ctx.lc1), at(ll, ctx.li1));
      aa(ctx.ns + m1p) = bqpd_real(1);
      // update steepest edge coefficients
      bqpd_real ep = e(p);
      bqpd_real eq = std::abs(ep / tp);
      bqpd_real tp_ = tp / ep;
      bqpd_real tpsq = tp_ * tp_;
      aqsol(ctx, A, n, -1, RView{}, at(aa, ctx.nu1), at(aa, ctx.mx1), aa, ll,
            at(ll, ctx.lc1), at(ll, ctx.li1));
      for (long i = 1; i <= m1p; ++i) aa(ctx.nu + i) = aa(ctx.ns + i) / ep;
      for (long i = m1p + 1; i <= n; ++i) aa(ctx.nu + i) = bqpd_real(0);
      e(p) = bqpd_real(0);
      for (long i = 1; i <= nmi; ++i) {
        if (e(i) > bqpd_real(0)) {
          [[maybe_unused]] long ijp = ll(ctx.li + i);
          bqpd_real ei = e(i);
          // NOTE: original uses the outer loop counter j here (not ijp); the
          // commented-out variant used ij. Replicated verbatim.
          bqpd_real ti = aa(ctx.nt + j) / ei;
          e(i) = std::max(ctx.emin,
                          ei * std::sqrt(std::max(
                                   tpsq - ti * (bqpd_real(2) * tp *
                                                    aa(ctx.nu + j) / ei -
                                                ti),
                                   bqpd_real(0))) *
                              eq);
        }
      }
      e(q) = std::max(ctx.emin, eq);
      ctx.m1 = m1p;
      ctx.mm = ctx.mm + ctx.m0;
      for (long ij = 1; ij <= ctx.m1; ++ij) aa(ctx.mm + ij) = aa(ctx.ns + ij);
      ll(ctx.lc + ctx.m1) = static_cast<int>(q);
      ll(ctx.li + q) = ctx.m1;
      ctx.mm = ctx.mm + ctx.m1;
      aa(ctx.mm) = tp;
      j = j + 1;
      goto L2;
    }
  L3:;
    // complete the vector ls
    for (long i = nn + 1; i <= n; ++i) {
      nk = nk + 1;
      ls(nk) = ll(i);
    }
    long jj = nk;
    for (long i = ctx.m1 + 1; i <= nn; ++i) {
      jj = jj + 1;
      ls(jj) = ll(i);
    }
  }
  for (long j = nm + 1; j <= nmi; ++j) e(std::abs(ls(j))) = bqpd_real(1);
  {
    long j = n;
    for (long i = 1; i <= nmi; ++i) {
      if (e(i) == bqpd_real(0)) {
        j = j + 1;
        ls(j) = static_cast<int>(i);
      }
    }
  }
  for (long j = nm + 1; j <= nmi; ++j) e(std::abs(ls(j))) = bqpd_real(0);
  if (mode > 2) {
    bqpd_real z = std::sqrt(ctx.eps);
    for (long j = 1; j <= n; ++j) {
      long i = std::abs(ls(j));
      e(i) = std::max(z, e(i));
    }
    for (long j = n + 1; j <= nmi; ++j) {
      long i = std::abs(ls(j));
      e(i) = bqpd_real(0);
    }
  }
  ctx.mp = -1;
  ctx.mq = -1;
  ifail = 0;
}

// subroutine refactor(n,nm,a,la,aa,ll,ifail)
void DenseL::refactor(SolverContext& ctx, MatrixA& A, long n, long nm, RView aa,
                      IView ll, int& ifail) {
  re_factor(ctx, A, n, nm, aa, at(aa, ctx.ns1), at(aa, ctx.nt1), ll,
            at(ll, ctx.lc1), at(ll, ctx.li1));
  check_L(ctx, n, aa, ifail);
}

// subroutine pivot(p,q,n,nm,a,la,e,aa,ll,ifail,info)
void DenseL::pivot(SolverContext& ctx, MatrixA& A, long p, long q, long n,
                   long nm, RView e, RView aa, IView ll, int& ifail,
                   IView info) {
  if (p != ctx.mp) {
    eptsol(ctx, A, n, p, RView{}, aa, at(aa, ctx.ns1), at(aa, ctx.nt1), ll,
           at(ll, ctx.lc1), at(ll, ctx.li1));
    e(p) = std::sqrt(scpr(bqpd_real(0), at(aa, ctx.ns1), at(aa, ctx.ns1),
                          ctx.m1 + 1));
    ctx.mp = static_cast<int>(p);
  }
  if (q != ctx.mq) {
    aqsol(ctx, A, n, q, RView{}, at(aa, ctx.nt1), at(aa, ctx.mx1), aa, ll,
          at(ll, ctx.lc1), at(ll, ctx.li1));
    ctx.mq = static_cast<int>(q);
  }
  // update steepest edge coefficients
  bqpd_real tp = aa(ctx.nt + ll(ctx.li + p));
  if (tp == bqpd_real(0)) tp = ctx.eps;
  bqpd_real ep = e(p);
  bqpd_real eq = std::abs(ep / tp);
  tp = tp / ep;
  bqpd_real tpsq = tp * tp;
  for (long i = 1; i <= ctx.m1 + 1; ++i) aa(ctx.nu + i) = aa(ctx.ns + i) / ep;
  for (long i = ctx.m1 + 2; i <= n; ++i) aa(ctx.nu + i) = bqpd_real(0);
  aqsol(ctx, A, n, -1, RView{}, at(aa, ctx.nu1), at(aa, ctx.mx1), aa, ll,
        at(ll, ctx.lc1), at(ll, ctx.li1));
  e(p) = bqpd_real(0);
  for (long i = 1; i <= nm; ++i) {
    if (e(i) > bqpd_real(0)) {
      long j = ll(ctx.li + i);
      bqpd_real ei = e(i);
      bqpd_real ti = aa(ctx.nt + j) / ei;
      e(i) = std::max(
          ctx.emin,
          ei * std::sqrt(std::max(
                   tpsq - ti * (bqpd_real(2) * tp * aa(ctx.nu + j) / ei - ti),
                   bqpd_real(0))) *
              eq);
    }
  }
  e(q) = std::max(ctx.emin, eq);
  info(1) = info(1) + 1;
  if (ctx.nup >= ctx.nfreq) {
    // refactorize L
    long ip = ll(ctx.li + p);
    if (p > n) {
      long qq = ll(ctx.lc + ctx.m1);
      ll(ctx.lc + ip) = static_cast<int>(qq);
      ll(ctx.li + qq) = static_cast<int>(ip);
      ctx.m1 = ctx.m1 - 1;
      ll(ctx.li + p) = 0;
    } else {
      long m1p = ctx.m1 + 1;
      ll(ip) = ll(m1p);
      ll(ctx.li + ll(ip)) = static_cast<int>(ip);
      ll(m1p) = static_cast<int>(p);
      ll(ctx.li + p) = static_cast<int>(m1p);
    }
    if (q > n) {
      if (ctx.m1 == ctx.mxm1) {
        ifail = 7;
        return;
      }
      ctx.m1 = ctx.m1 + 1;
      ll(ctx.lc + ctx.m1) = static_cast<int>(q);
      ll(ctx.li + q) = ctx.m1;
    } else {
      long iq = ll(ctx.li + q);
      long m1p = ctx.m1 + 1;
      ll(iq) = ll(m1p);
      ll(ctx.li + ll(iq)) = static_cast<int>(iq);
      ll(m1p) = static_cast<int>(q);
      ll(ctx.li + q) = static_cast<int>(m1p);
    }
    re_factor(ctx, A, n, nm, aa, at(aa, ctx.ns1), at(aa, ctx.nt1), ll,
              at(ll, ctx.lc1), at(ll, ctx.li1));
  } else {
    // update L
    ctx.nup = ctx.nup + 1;
    bool did_c_flma = true;
    if (p <= n) {
      if (ctx.m1 == ctx.mxm1) {
        ifail = 7;
        return;
      }
      bqpd_real z;
      long iz;
      linf(ctx.m1, at(aa, ctx.ns1), z, iz);
      if (z <= bqpd_real(4)) {
        if (ctx.m0 + ctx.m1 == ctx.mxm1) {
          // re-centre triangle
          long ii = ctx.mm0;
          long mo = ctx.m0;
          ctx.m0 = ctx.m0 / 2;
          ctx.mm0 = static_cast<int>((long)ctx.m0 * (ctx.m0 + 1) / 2);
          ctx.mm = ctx.mm0;
          for (long i = 1; i <= ctx.m1; ++i) {
            ii = ii + mo + i;
            ctx.mm = ctx.mm + ctx.m0 + i;
            for (long jd = 1 - i; jd <= 0; ++jd) aa(ctx.mm + jd) = aa(ii + jd);
          }
        }
        for (long i = 1; i <= ctx.m1; ++i) aa(ctx.mm + ctx.m0 + i) = aa(ctx.ns + i);
        did_c_flma = false;  // goto 1 (skip c_flma)
      }
    }
    if (did_c_flma) {
      c_flma(ctx, A, n, p, aa, ll, at(ll, ctx.lc1), at(ll, ctx.li1));
    }
    // label 1
    if (q <= n) {
      r_flma(ctx, A, n, q, aa, ll, at(ll, ctx.lc1), at(ll, ctx.li1));
    } else {
      ctx.m1 = ctx.m1 + 1;
      ctx.mm = ctx.mm + ctx.m0 + ctx.m1;
      aa(ctx.mm) = bqpd_real(1);
      aa(ctx.mm) = A.aiscpri1(n, q - n, at(aa, ctx.mm - ctx.m1 + 1),
                              bqpd_real(0), ll, at(ll, ctx.li1), ctx.m1);
      if (std::abs(aa(ctx.mm)) <= ctx.eps) aa(ctx.mm) = ctx.eps;
      ll(ctx.lc + ctx.m1) = static_cast<int>(q);
      ll(ctx.li + q) = ctx.m1;
    }
    ctx.mp = -1;
    ctx.mq = -1;
  }
  check_L(ctx, n, aa, ifail);
}

// subroutine fbsub(n,jmin,jmax,a,la,q,b,x,ls,aa,ll,save)
void DenseL::fbsub(SolverContext& ctx, MatrixA& A, long n, long jmin, long jmax,
                   long q, RView b, RView x, IView ls, RView aa, IView ll,
                   bool save) {
  if (save) {
    if (q != ctx.mq) {
      aqsol(ctx, A, n, q, b, at(aa, ctx.nt1), at(aa, ctx.mx1), aa, ll,
            at(ll, ctx.lc1), at(ll, ctx.li1));
      ctx.mq = static_cast<int>(q);
    }
    for (long j = jmin; j <= jmax; ++j) {
      long i = std::abs(ls(j));
      x(i) = aa(ctx.nt + ll(ctx.li + i));
    }
  } else {
    aqsol(ctx, A, n, q, b, at(aa, ctx.nu1), at(aa, ctx.mx1), aa, ll,
          at(ll, ctx.lc1), at(ll, ctx.li1));
    for (long j = jmin; j <= jmax; ++j) {
      long i = std::abs(ls(j));
      x(i) = aa(ctx.nu + ll(ctx.li + i));
    }
  }
}

// subroutine tfbsub(n,a,la,p,b,x,aa,ll,ep,save)
void DenseL::tfbsub(SolverContext& ctx, MatrixA& A, long n, long p, RView b,
                    RView x, RView aa, IView ll, bqpd_real& ep, bool save) {
  if (save) {
    if (p != ctx.mp) {
      eptsol(ctx, A, n, p, b, aa, at(aa, ctx.ns1), at(aa, ctx.nt1), ll,
             at(ll, ctx.lc1), at(ll, ctx.li1));
      ctx.mp = static_cast<int>(p);
    }
    for (long i = 1; i <= n; ++i) x(ll(i)) = aa(ctx.ns + i);
    if (p > 0)
      ep = std::sqrt(scpr(bqpd_real(0), at(aa, ctx.ns1), at(aa, ctx.ns1),
                          ctx.m1 + 1));
  } else {
    eptsol(ctx, A, n, p, b, aa, at(aa, ctx.nu1), at(aa, ctx.nt1), ll,
           at(ll, ctx.lc1), at(ll, ctx.li1));
    for (long i = 1; i <= n; ++i) x(ll(i)) = aa(ctx.nu + i);
  }
}

// subroutine newg
void DenseL::newg(SolverContext& ctx) { ctx.mq = -1; }

} // namespace bqpd

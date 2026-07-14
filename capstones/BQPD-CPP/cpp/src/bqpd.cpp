// BQPD-CPP: thread-safe C++ port of BQPD.
// Original: Copyright, University of Dundee (R. Fletcher), June 1996.
// This file is an AI-assisted translation / derivative work. See ../../NOTICE.
//
// bqpd.cpp — port of bqpd.f: the main active-set QP solver plus its private
// helper subroutines (ratio, update, optest, signs, signst, stmap, warm_start,
// residuals, setrp, refine_s, reset_w, setfg1, setfg2).
//
// The main routine's Fortran label/GOTO control flow is preserved verbatim as
// C++ labels + goto so the port stays auditable against bqpd.f. The debug-only
// `check` routine is omitted (all its call sites are commented out in bqpd.f).
// block data defaults -> SolverContext::reset(). All COMMON state is in ctx;
// alphac/vstepc are bqpd-local (no other TU reads them).

#include "bqpd/bqpd.hpp"

#include "bqpd/auxil.hpp"
#include "bqpd/util.hpp"

#include <cmath>

namespace bqpd {

namespace {

inline bqpd_real sign(bqpd_real a, bqpd_real b) {
  // Fortran sign(a,b): |a| with the sign of b (b==0 -> +).
  return b >= bqpd_real(0) ? std::abs(a) : -std::abs(a);
}

// ---- ratio: two-sided ratio test (bqpd.f:1243) ----------------------------
void ratio(long jmin, long jmax, RView r, RView w, RView bl, RView bu, IView ls,
           bqpd_real& amax, bqpd_real& alpha, long& qqj, long& qqj1) {
  bqpd_real alpha1 = bqpd_real(1e37);
  qqj1 = 0;
  for (long j = jmin; j <= jmax; ++j) {
    long i = std::abs(ls(j));
    bqpd_real wi = w(i);
    if (wi == bqpd_real(0)) continue;
    bqpd_real ri = r(i);
    bqpd_real z;
    if (wi > bqpd_real(0)) {
      if (ri < bqpd_real(0)) continue;
      z = ri / wi;
    } else {
      if (ri < bqpd_real(0)) {
        z = ri / wi;
        if (z < alpha1) {
          alpha1 = z;
          qqj1 = j;
        }
      }
      z = (bl(i) - bu(i) + ri) / wi;
    }
    if (z >= amax) continue;
    amax = z;
    qqj = j;
  }
  if (qqj1 > 0 && alpha1 <= amax) {
    for (long j = jmin; j <= jmax; ++j) {
      long i = std::abs(ls(j));
      bqpd_real wi = w(i);
      if (wi >= bqpd_real(0)) continue;
      bqpd_real ri = r(i);
      if (ri < bqpd_real(0)) {
        bqpd_real z = ri / wi;
        if (z > alpha1 && z <= amax) {
          alpha1 = z;
          qqj1 = j;
        }
      }
    }
    alpha = alpha1;
    qqj = qqj1;
  } else {
    qqj1 = 0;
    alpha = amax;
  }
}

// ---- update: update g,r,w,x along the step (bqpd.f:1298) -------------------
void update(SolverContext& /*ctx*/, MatrixA& A, long n, long jmin, long nm,
            RView g, RView r, RView w, RView x, RView bl, RView bu, IView ls,
            bqpd_real alpha, long& n_inf, bqpd_real& f, bqpd_real tol) {
  n_inf = 0;
  f = bqpd_real(0);
  for (long j = jmin; j <= nm; ++j) {
    long i = std::abs(ls(j));
    bqpd_real y = alpha * w(i);
    if (y != bqpd_real(0)) {
      if (i <= n) {
        if (ls(j) > 0)
          x(i) = x(i) - y;
        else
          x(i) = x(i) + y;
      }
      bqpd_real ri = r(i) - y;
      bqpd_real s = sign(bqpd_real(1), static_cast<bqpd_real>(ls(j)));
      if (y < bqpd_real(0)) {
        bqpd_real ro = bu(i) - bl(i) - ri;
        if (ro < ri) {
          ri = std::max(ro, bqpd_real(0));
          w(i) = -w(i);
          ls(j) = -ls(j);
        }
      }
      if (std::abs(ri) <= tol) ri = bqpd_real(0);
      if (r(i) < bqpd_real(0)) {
        if (ri >= bqpd_real(0)) {
          // remove contribution to gradient
          if (i > n)
            A.saipy(s, i - n, g, n);
          else
            g(i) = g(i) + s;
        } else {
          n_inf = n_inf + 1;
          f = f - ri;
        }
      }
      r(i) = ri;
    } else if (r(i) < bqpd_real(0)) {
      n_inf = n_inf + 1;
      f = f - r(i);
    }
  }
}

// ---- optest: optimality test (bqpd.f:1348) --------------------------------
void optest(long jmin, long jmax, RView r, RView e, IView ls, bqpd_real& rp,
            long& pj) {
  rp = bqpd_real(0);
  for (long j = jmin; j <= jmax; ++j) {
    long i = std::abs(ls(j));
    bqpd_real ri = r(i) / e(i);
    if (ri >= rp) continue;
    rp = ri;
    pj = j;
  }
}

// ---- signs: change signs of denominators (bqpd.f:1363) --------------------
void signs(long jmin, long jmax, bool plus, RView w, IView ls, bqpd_real tol) {
  for (long j = jmin; j <= jmax; ++j) {
    long i = std::abs(ls(j));
    bqpd_real wi = w(i);
    if (wi == bqpd_real(0)) continue;
    if (std::abs(wi) <= tol) {
      w(i) = bqpd_real(0);
      continue;
    }
    // plus .neqv. (ls(j)>=0)
    if (plus != (ls(j) >= 0)) w(i) = -wi;
  }
}

// ---- signst: transfer with sign change (bqpd.f:1383) ----------------------
void signst(long jmin, long jmax, bool plus, RView r, RView w, RView e,
            IView ls, bqpd_real tol) {
  for (long j = jmin; j <= jmax; ++j) {
    long i = std::abs(ls(j));
    if (std::abs(w(i)) <= e(i) * tol) {
      r(i) = bqpd_real(0);
    } else if (plus == (ls(j) >= 0)) {
      r(i) = w(i);
    } else {
      r(i) = -w(i);
    }
  }
}

// ---- stmap: set storage map for ws/lws (bqpd.f:1401) ----------------------
void stmap(SolverContext& ctx, long n, long nm, long kmax) {
  // real storage (ws)
  ctx.kkk = kmax * (kmax + 9) / 2 + nm + n;
  ctx.irh1 = ctx.kk + 1;
  ctx.na1 = ctx.irh1 + kmax * (kmax + 1) / 2;
  ctx.na = ctx.na1 - 1;
  ctx.nb1 = ctx.na1 + nm;
  ctx.nb = ctx.nb1 - 1;
  ctx.ka1 = ctx.nb1 + n;
  ctx.kb1 = ctx.ka1 + kmax;
  ctx.kc1 = ctx.kb1 + kmax;
  ctx.irg1 = ctx.kc1 + kmax;
  ctx.lu1 = ctx.irg1 + kmax;
  // integer storage (lws)
  ctx.lll = kmax;
  ctx.lv = ctx.ll;
  ctx.lv1 = ctx.ll + 1;
  ctx.ll1 = ctx.lv1 + kmax;
}

// ---- warm_start (bqpd.f:1531) ---------------------------------------------
void warm_start(SolverContext& ctx, MatrixA& A, Factorization& F, long n,
                long /*nm*/, long nk, RView x, RView bl, RView bu, RView b,
                IView ls, IView lv, RView aa, IView ll, RView an,
                bqpd_real& vstep) {
  for (long j = 1; j <= nk; ++j) {
    long i = std::abs(ls(j));
    if (i <= n) {
      b(i) = bqpd_real(0);
      bqpd_real ri = x(i) - bl(i);
      bqpd_real ro = bu(i) - x(i);
      if (ri <= ro) {
        ls(j) = static_cast<int>(i);
        if (std::abs(ri) <= ctx.tol) x(i) = bl(i);
      } else {
        ls(j) = static_cast<int>(-i);
        if (std::abs(ro) <= ctx.tol) x(i) = bu(i);
      }
    }
  }
  for (long j = 1; j <= nk; ++j) {
    long i = std::abs(ls(j));
    if (i > n) {
      if (ls(j) >= 0)
        b(i) = static_cast<bqpd_real>(A.daiscpr(n, i - n, x, -bl(i)));
      else
        b(i) = static_cast<bqpd_real>(A.daiscpr(n, i - n, x, -bu(i)));
    }
  }
  for (long j = 1; j <= n - nk; ++j) b(lv(j)) = bqpd_real(0);
  bqpd_real ep;
  F.tfbsub(ctx, A, n, 0, b, an, aa, ll, ep, false);
  long i;
  linf(n, an, vstep, i);
  if (ctx.iprint >= 1 && ctx.nout)
    *ctx.nout << " infinity norm of vertical step = " << vstep << "\n";
  for (long j = 1; j <= nk; ++j) {
    long ii = std::abs(ls(j));
    if (ii <= n) an(ii) = bqpd_real(0);
  }
  for (long ii = 1; ii <= n; ++ii) x(ii) = x(ii) - an(ii);
}

// ---- residuals (bqpd.f:1588) ----------------------------------------------
void residuals(SolverContext& ctx, MatrixA& A, long n, long jmin, long nm,
               RView x, RView bl, RView bu, RView r, IView ls, long& qj,
               long& ninf) {
  bqpd_real rq = bqpd_real(0);
  ninf = 0;
  for (long j = jmin; j <= nm; ++j) {
    long i = std::abs(ls(j));
    accum_t z;
    if (i > n)
      z = A.daiscpr(n, i - n, x, 0.0);
    else
      z = dble(x(i));
    accum_t ri = z - dble(bl(i));
    accum_t ro = dble(bu(i)) - z;
    if (ri <= ro) {
      ls(j) = static_cast<int>(i);
    } else {
      ri = ro;
      ls(j) = static_cast<int>(-i);
    }
    if (std::abs(ri) <= ctx.tol) ri = 0.0;
    if (ri < 0.0) {
      ninf = ninf + 1;
      if (ri < rq) {
        qj = j;
        rq = static_cast<bqpd_real>(ri);
      }
    }
    r(i) = static_cast<bqpd_real>(ri);
  }
}

// ---- setrp (bqpd.f:1623) --------------------------------------------------
void setrp(bool psb, bool plen, bqpd_real alpha, bqpd_real& xp, bqpd_real blp,
           bqpd_real bup, bqpd_real& gp, bqpd_real& rpu, int& lspj, long& infb,
           bqpd_real& fb, bqpd_real tol) {
  if (psb) {
    bqpd_real t = sign(alpha, static_cast<bqpd_real>(lspj));
    if (xp < blp) {
      fb = fb + xp - blp;
      xp = xp + t;
      lspj = std::abs(lspj);
      rpu = xp - blp;
      infb = infb - 1;
      if (fb <= tol) fb = bqpd_real(0);
      if (rpu >= -tol) {
        xp = blp;
        gp = gp + bqpd_real(1);
      }
    } else if (xp > bup) {
      fb = fb + bup - xp;
      xp = xp + t;
      lspj = -std::abs(lspj);
      rpu = bup - xp;
      infb = infb - 1;
      if (fb <= tol) fb = bqpd_real(0);
      if (rpu >= -tol) {
        xp = bup;
        gp = gp - bqpd_real(1);
      }
    } else {
      xp = xp + t;
      rpu = bup - xp;
      t = xp - blp;
      if (t <= rpu) {
        rpu = std::max(t, bqpd_real(0));
        lspj = std::abs(lspj);
      } else {
        rpu = std::max(rpu, bqpd_real(0));
        lspj = -std::abs(lspj);
      }
    }
  } else {
    if (plen) xp = xp + sign(alpha, static_cast<bqpd_real>(lspj));
    rpu = std::max(bup - blp - alpha, bqpd_real(0));
    if (alpha <= rpu) {
      rpu = alpha;
    } else {
      lspj = -lspj;
    }
  }
  if (std::abs(rpu) <= tol) rpu = bqpd_real(0);
}

// ---- refine_s (bqpd.f:1678) -----------------------------------------------
void refine_s(SolverContext& ctx, MatrixA& A, Factorization& F, long p, long nk,
              long n, IView ls, RView s, RView ds, RView aa, IView ll) {
  for (long j = 1; j <= nk; ++j) {
    long i = std::abs(ls(j));
    if (i > n) s(i) = static_cast<bqpd_real>(A.daiscpr(n, i - n, s, 0.0));
  }
  if (p <= n)
    s(p) = bqpd_real(0);
  else
    s(p) = static_cast<bqpd_real>(A.daiscpr(n, p - n, s, -1.0));
  bqpd_real ep;
  F.tfbsub(ctx, A, n, 0, s, ds, aa, ll, ep, false);
  for (long i = 1; i <= n; ++i) s(i) = s(i) - ds(i);
  if (p <= n) s(p) = bqpd_real(1);
}

// ---- reset_w (bqpd.f:1703) ------------------------------------------------
void reset_w(MatrixA& A, long jmin, long jmax, bool plus, long n, RView w,
             IView ls, RView s, bqpd_real sml) {
  for (long j = jmin; j <= jmax; ++j) {
    long i = std::abs(ls(j));
    bqpd_real wi = w(i);
    if (wi == bqpd_real(0)) continue;
    bqpd_real z;
    if (i <= n)
      z = s(i);
    else
      z = A.aiscpr(n, i - n, s, bqpd_real(0));
    if (std::abs(z) <= sml) {
      w(i) = bqpd_real(0);
      continue;
    }
    if (plus != (ls(j) >= 0))
      w(i) = -z;
    else
      w(i) = z;
  }
}

// ---- setfg1: phase-1 objective & gradient (bqpd.f:1729) --------------------
void setfg1(MatrixA& A, long n, long nm, RView x, RView bl, RView bu,
            bqpd_real& f, bqpd_real& fb, RView g, long peq, long lp1, long nk1,
            IView ls, RView r) {
  for (long i = 1; i <= n; ++i) g(i) = bqpd_real(0);
  fb = bqpd_real(0);
  for (long j = peq + 1; j <= lp1 - 1; ++j) {
    long i = std::abs(ls(j));
    if (x(i) < bl(i)) {
      fb = fb + bl(i) - x(i);
      g(i) = g(i) - bqpd_real(1);
    } else if (x(i) > bu(i)) {
      fb = fb + x(i) - bu(i);
      g(i) = g(i) + bqpd_real(1);
    }
  }
  f = fb;
  for (long j = nk1; j <= nm; ++j) {
    long i = std::abs(ls(j));
    if (r(i) < bqpd_real(0)) {
      f = f - r(i);
      if (i <= n) {
        g(i) = g(i) - sign(bqpd_real(1), static_cast<bqpd_real>(ls(j)));
      } else {
        bqpd_real sign_ = sign(bqpd_real(1), static_cast<bqpd_real>(ls(j)));
        A.saipy(-sign_, i - n, g, n);
      }
    }
  }
}

// ---- setfg2: feasible objective & gradient (bqpd.f:1762) -------------------
void setfg2(SolverContext& ctx, MatrixA& A, long n, long kmax, RView x,
            bqpd_real& f, RView g, RView ws, IView lws) {
  if (kmax == 0) {
    for (long i = 1; i <= n; ++i) g(i) = bqpd_real(0);
    A.saipy(bqpd_real(1), 0, g, n);
    f = scpr(bqpd_real(0), x, g, n);
  } else {
    ctx.gdotx(n, x, ws, lws, g);
    A.saipy(bqpd_real(1), 0, g, n);
    f = bqpd_real(0.5) * scpr(A.aiscpr(n, 0, x, bqpd_real(0)), g, x, n);
  }
}

} // namespace

// ===========================================================================
//  Main solver (bqpd.f:7-1227)
// ===========================================================================
void bqpd(SolverContext& ctx, MatrixA& A, Factorization& F, long n, long m,
          long& k, long kmax, RView x, RView bl, RView bu, bqpd_real& f,
          bqpd_real fmin, RView g, RView r, RView w, RView e, IView ls,
          RView alp, IView lp, long mlp, long& peq, RView ws, IView lws,
          int m0de, int& ifail, IView info) {
  const long ncyc = 4, ncyc2 = 8;
  // convenient references to the tolerance/refactor scalars in ctx
  const bqpd_real eps = ctx.eps, tol = ctx.tol;
  const bqpd_real sgnf = ctx.sgnf;
  const int nrep = ctx.nrep, npiv = ctx.npiv, nres = ctx.nres;

  // bqpd-local former-COMMON scalars (alphac/vstepc: no other TU reads them)
  bqpd_real alpha = 0, rp = 0, vstep = 0;
  long qqj = 0, qqj1 = 0;

  // integer scratch for the cycle-detection ring buffer lcyc(1:ncyc2)
  int lcyc_buf[ncyc2 + 1];
  IView lcyc{lcyc_buf};  // 1-based

  bool psb = false, degen = false, eqty = false;
  int mode = m0de;
  long iter = 0;
  info(1) = 0;
  if (m < 0 || n <= 0 || mlp < 2 || mode < 0 || mode > 6 || kmax < 0) {
    ifail = 4;
    return;
  }
  bqpd_real small = std::max(bqpd_real(10) * tol, std::sqrt(eps));
  bqpd_real smallish = std::max(std::sqrt(small), bqpd_real(10) * small);
  bqpd_real tolp1 = tol + bqpd_real(1);
  long nm = n + m;
  long nmi = nm;
  long irep = 0, ires = 0, mres = 0;
  ctx.nup = 0;
  bqpd_real bestf = bqpd_real(1e37);
  int phase = 1;
  for (long i = 1; i <= nm; ++i) {
    if (bl(i) > bu(i)) {
      ifail = 2;
      return;
    }
  }

  // locals carried across the label web
  long nk = 0, lev = 1, ninf = 0, qj = 0, infb = 0, n_inf = 0;
  long p = 0, q = 0, pj = 0, qqq = 0, pv = 0, qqv = 0, pp = 0, plev = 0;
  long mpiv = 0, psb1 = 0;
  bqpd_real f_unused;  // (setfg local f targets)
  bqpd_real sgs = 0, smx = 0, hstep = 0, vstepv = 0, gnorm = 0, gtol = 0;
  bqpd_real fold = 0, fb = 0, ff = 0, df = 0, rpu = 0, sml = 0, amax = 0;
  bqpd_real zmx = 0, wqq = 0;
  (void)df; (void)vstepv; (void)f_unused;

  if (mode <= 2) {
    for (long i = 1; i <= n; ++i) x(i) = std::min(bu(i), std::max(bl(i), x(i)));
    stmap(ctx, n, nm, kmax);
    if (mode == 0) {
      nk = 0;
    } else if (mode == 1) {
      nk = 0;
      for (long i = 1; i <= nm; ++i) {
        if (bu(i) - bl(i) <= tol) {
          nk = nk + 1;
          ls(nk) = static_cast<int>(i);
        }
      }
    } else {
      nk = n - k;
    }
  } else {
    nk = n - k;
  }

L3:
  lev = 1;
  if (mode <= 3 || mode == 5) {
    // set up factors of basis matrix and permutation vectors
    ifail = mode;
    F.start_up(ctx, A, n, nm, nmi, nk, e, ls, ws + (ctx.lu1 - 1),
               lws + (ctx.ll1 - 1), mode, ifail);
    if (ifail > 0) return;
    if (mode <= 3) nk = n;
  }
  // collect active near-equality c/s
  peq = 0;
  for (long j = 1; j <= nk; ++j) {
    long i = std::abs(ls(j));
    if (bu(i) - bl(i) <= tol) {
      if (i <= n) x(i) = std::min(bu(i), std::max(bl(i), x(i)));
      peq = peq + 1;
      { int a_ = ls(peq), b_ = ls(j); iexch(a_, b_); ls(peq) = a_; ls(j) = b_; }
    }
  }
  k = n - nk;

L5:
  // refinement step loop
  mpiv = iter + npiv;
  if (mode == 0) goto L8;
  warm_start(ctx, A, F, n, nm, nk, x, bl, bu, r, ls, lws + (ctx.lv1 - 1),
             ws + (ctx.lu1 - 1), lws + (ctx.ll1 - 1), ws + (ctx.na1 - 1),
             vstep);
  if (vstep > tol) mpiv = 0;
  if (mode == 4) {
    for (long i = ctx.lv1; i <= ctx.lv + k; ++i) {
      long qq = lws(i);
      for (long j = nk + 1; j <= nm; ++j) {
        if (std::abs(ls(j)) == qq) {
          nk = nk + 1;
          { int a_=ls(nk),b_=ls(j); iexch(a_,b_); ls(nk)=a_; ls(j)=b_; }
          if (bu(qq) - bl(qq) <= tol) {
            x(qq) = std::min(bu(qq), std::max(bl(qq), x(qq)));
            { int a_=ls(nk),b_=ls(lp(1)); iexch(a_,b_); ls(nk)=a_; ls(lp(1))=b_; }
            peq = peq + 1;
            { int a_=ls(peq),b_=ls(lp(1)); iexch(a_,b_); ls(peq)=a_; ls(lp(1))=b_; }
            lp(1) = lp(1) - 1;
          }
          goto L6;
        }
      }
    L6:;
    }
    nk = n;
    k = 0;
  }
  if (k > 0) {
    hot_start(ctx, A, F, n, k, kmax, x, ws + (ctx.na1 - 1), ws + (ctx.nb1 - 1),
              ws + (ctx.irh1 - 1), ws + (ctx.ka1 - 1), lws + (ctx.lv1 - 1), w,
              ls, ws + (ctx.lu1 - 1), lws + (ctx.ll1 - 1), ws, lws, hstep);
    if (hstep > tol) mpiv = 0;
  }

L8:
  // calculate residuals of inactive c/s
  residuals(ctx, A, n, nk + 1, nm, x, bl, bu, r, ls, qj, ninf);
  if (ninf == 0 || k == 0) goto L9;
  // try dual asm iterations
  if (ninf > k) {
    for (long i = 1; i <= n; ++i) x(i) = ws(ctx.nb + i);
    mode = 4;
    goto L5;
  }
  q = std::abs(ls(qj));
  qinv(q, qqv, k, ws + (ctx.kb1 - 1), lws + (ctx.lv1 - 1));
  if (qqv == 0) {
    ztaq(ctx, A, F, q, n, k, w, ws + (ctx.kb1 - 1), w, lws + (ctx.lv1 - 1),
         ws + (ctx.lu1 - 1), lws + (ctx.ll1 - 1));
    linf(k, ws + (ctx.kb1 - 1), zmx, pv);
    if (zmx <= tol) {
      mode = 4;
      goto L5;
    }
  }
  for (long i = 0; i <= k - 1; ++i) ws(ctx.kc1 + i) = ws(ctx.kb1 + i);
  {
    long kk_;
    rtsol(k, kk_, kmax, ws + (ctx.irh1 - 1), ws + (ctx.kc1 - 1));
    sgs = scpr(bqpd_real(0), ws + (ctx.kc1 - 1), ws + (ctx.kc1 - 1), k);
    rsol(k, kk_, kmax, ws + (ctx.irh1 - 1), ws + (ctx.kc1 - 1));
  }
  zprod(ctx, A, F, 0, n, k, ws + (ctx.na1 - 1), ws + (ctx.kc1 - 1),
        lws + (ctx.lv1 - 1), w, ls, ws + (ctx.lu1 - 1), lws + (ctx.ll1 - 1));
  if (qqv == 0) {
    p = lws(ctx.lv + pv);
    if (ctx.iprint >= 2 && ctx.nout)
      *ctx.nout << "replace " << p << " by " << q << "\n";
    F.pivot(ctx, A, p, q, n, nmi, e, ws + (ctx.lu1 - 1), lws + (ctx.ll1 - 1),
            ifail, info);
    if (ifail >= 1) {
      if (ifail >= 2) return;
      if (ctx.iprint >= 1 && ctx.nout) *ctx.nout << "dual step fails\n";
      mode = 2;
      goto L3;
    }
  } else {
    p = 0;
    pv = qqv;
  }
  alpha = r(q) / sign(sgs, static_cast<bqpd_real>(ls(qj)));
  for (long i = 1; i <= n; ++i) {
    ws(ctx.nb + i) = x(i);
    x(i) = x(i) + alpha * ws(ctx.na + i);
  }
  reduce(ctx, k, kmax, p, pv, ws + (ctx.irh1 - 1), ws + (ctx.irg1 - 1),
         lws + (ctx.lv1 - 1), ws + (ctx.ka1 - 1), ws + (ctx.kb1 - 1),
         ws + (ctx.kc1 - 1), sgs, false);
  nk = nk + 1;
  { int a_=ls(qj),b_=ls(nk); iexch(a_,b_); ls(qj)=a_; ls(nk)=b_; }
  if (bu(q) - bl(q) <= tol) {
    ws(ctx.nb + q) = bl(q);
    peq = peq + 1;
    { int a_=ls(peq),b_=ls(nk); iexch(a_,b_); ls(peq)=a_; ls(nk)=b_; }
  }
  goto L8;

L9:
  // remove redundant equations
  if (mode == 1) {
    for (long j = nm; j >= n + 1; --j) {
      long i = std::abs(ls(j));
      if (r(i) == bqpd_real(0) && bu(i) - bl(i) <= tol) {
        { int a_=ls(j),b_=ls(nm); iexch(a_,b_); ls(j)=a_; ls(nm)=b_; }
        nm = nm - 1;
      }
    }
    if (ctx.iprint >= 1 && ctx.nout)
      *ctx.nout << (nmi - nm) << "  redundant equations\n";
  }
  // collect pseudo-bounds
  infb = 0;
  lp(1) = static_cast<int>(peq + 1);
  for (long j = lp(1); j <= nk; ++j) {
    long i = std::abs(ls(j));
    if (i <= n) {
      if (std::abs(x(i) - bl(i)) <= tol) {
        x(i) = bl(i);
        ls(j) = static_cast<int>(i);
      } else if (std::abs(x(i) - bu(i)) <= tol) {
        x(i) = bu(i);
        ls(j) = static_cast<int>(-i);
      } else {
        { int a_=ls(j),b_=ls(lp(1)); iexch(a_,b_); ls(j)=a_; ls(lp(1))=b_; }
        if (x(i) < bl(i) || x(i) > bu(i)) infb = infb + 1;
        lp(1) = lp(1) + 1;
      }
    }
  }
  ninf = ninf + infb;
  gtol = tol;

L10:
  // phase 1 loop
  if (ninf == 0) {
    if (ctx.iprint >= 1 && ctx.nout)
      *ctx.nout << "FEASIBILITY OBTAINED at level 1\n";
    setfg2(ctx, A, n, kmax, x, f, g, ws, lws);
    fold = f;
    psb1 = lp(1) - peq;
    fb = bqpd_real(0);
    qqq = 0;
  } else {
    setfg1(A, n, nm, x, bl, bu, f, fb, g, peq, lp(1), nk + 1, ls, r);
  }
  gnorm = std::sqrt(scpr(bqpd_real(0), g, g, n));
  gtol = std::max(tol * gnorm, gtol);
  F.newg(ctx);
  for (long i = 1; i <= ncyc2; ++i) lcyc(i) = static_cast<int>(-i);
  goto L16;

L15:
  // start of major iteration
  if (ninf == 0 && kmax > 0) {
    ctx.gdotx(n, x, ws, lws, g);
    A.saipy(bqpd_real(1), 0, g, n);
    gnorm = std::max(gnorm, std::sqrt(scpr(bqpd_real(0), g, g, n)));
    if (fold - f <= std::max(tol, std::abs(fold) * smallish) &&
        psb1 == lp(1) - peq)
      gtol = bqpd_real(2) * gtol;
    fold = f;
    psb1 = lp(1) - peq;
    gtol = std::max(tol * gnorm, gtol);
    F.newg(ctx);
  }
  // cycle detection
  {
    bool broke = false;
    for (long i = 1; i <= ncyc; ++i) {
      if (lcyc(i) != lcyc(i + ncyc)) {
        broke = true;
        break;
      }
    }
    if (!broke) gtol = bqpd_real(10) * gtol;
  }

L16:
  // calculate multipliers
  F.fbsub(ctx, A, n, 1, nk, 0, g, w, ls, ws + (ctx.lu1 - 1),
          lws + (ctx.ll1 - 1), true);
  signst(1, nk, true, r, w, e, ls, gtol);

L20:
  // make psb multipliers negative sign
  for (long j = peq + 1; j <= lp(1) - 1; ++j) {
    long i = std::abs(ls(j));
    if (r(i) > bqpd_real(0)) {
      r(i) = -r(i);
      ls(j) = -ls(j);
    }
  }
  if (ninf == 0 && qqq > 0) r(qqq) = std::max(bqpd_real(0), r(qqq));
  rp = bqpd_real(0);
  optest(peq + 1, nk, r, e, ls, rp, pj);

L25:
  if (rp == bqpd_real(0)) {
    if (ctx.iprint >= 2 && ctx.nout) *ctx.nout << "OPTIMAL at level 1\n";
    irep = irep + 1;
    if (irep <= nrep && iter > mpiv) {
      if (ctx.iprint >= 1 && ctx.nout)
        *ctx.nout << "refinement step # " << irep << "\n";
      mode = 6;
      goto L5;
    }
    if (ninf > 0) {
      ifail = 3;
      return;
    }
    // tidy up x
    for (long j = lp(1); j <= nk; ++j) {
      long i = std::abs(ls(j));
      if (i <= n) {
        if (ls(j) >= 0)
          x(i) = bl(i);
        else
          x(i) = bu(i);
      }
    }
    for (long i = 1; i <= n; ++i) x(i) = std::max(std::min(x(i), bu(i)), bl(i));
    for (long j = nk + 1; j <= nm; ++j) {
      long i = std::abs(ls(j));
      if (r(i) == bqpd_real(0) && i <= n) {
        if (ls(j) >= 0)
          x(i) = bl(i);
        else
          x(i) = bu(i);
      }
    }
    ifail = 0;
    return;
  }
  degen = false;
  psb = pj < lp(1);
  if (psb) lp(1) = lp(1) - 1;
  { int a_=ls(pj),b_=ls(lp(1)); iexch(a_,b_); ls(pj)=a_; ls(lp(1))=b_; }

L30:
  pj = lp(1);
  p = std::abs(ls(pj));
  qqq = 0;
  // calculate denominators
  major_s(ctx, A, F, p, n, k, kmax, ws + (ctx.lu1 - 1), lws + (ctx.ll1 - 1),
          ws + (ctx.na1 - 1), ws + (ctx.nb1 - 1), ws + (ctx.irh1 - 1),
          ws + (ctx.ka1 - 1), ws + (ctx.kb1 - 1), ws + (ctx.kc1 - 1),
          lws + (ctx.lv1 - 1), ws, lws, nk + 1, nm, w, ls, sgs, pp, smx,
          e(p));
  signs(nk + 1, nm, ls(pj) < 0, w, ls, tol);
  if (degen) {
    // reset r and w from level 2
    for (long j = lp(2); j <= nm; ++j) {
      long i = std::abs(ls(j));
      w(i) = std::min(w(i), bqpd_real(0));
      r(i) = bqpd_real(0);
    }
  }
  // check consistency of r(p)
  rp = scpr(bqpd_real(0), g, ws + (ctx.na1 - 1), n);
  if (ls(pj) < 0) rp = -rp;
  if (std::abs(rp - r(p)) >= -sgnf * r(p)) {
    refine_s(ctx, A, F, p, nk, n, ls, ws + (ctx.na1 - 1), ws + (ctx.nb1 - 1),
             ws + (ctx.lu1 - 1), lws + (ctx.ll1 - 1));
    rp = scpr(bqpd_real(0), g, ws + (ctx.na1 - 1), n);
    if (ls(pj) < 0) rp = -rp;
    if (std::abs(rp) <= gtol * e(p)) {
      if (psb) lp(1) = static_cast<int>(pj + 1);
      r(p) = bqpd_real(0);
      goto L20;
    }
    if (std::abs(rp - r(p)) >= -sgnf * r(p)) {
      if (psb) lp(1) = static_cast<int>(pj + 1);
      r(p) = bqpd_real(0);
      goto L20;
    }
    r(p) = rp;
  }
  rp = r(p);
  if (ninf == 0 && sgs > eps) {
    ff = f - bqpd_real(0.5) * (rp / sgs) * rp;
    if (ff >= f * tolp1) {
      if (psb) lp(1) = static_cast<int>(pj + 1);
      r(p) = bqpd_real(0);
      goto L20;
    }
  }

L35:
  sml = smallish;

L40:
  // line search
  if (psb) {
    if (ls(pj) > 0) {
      if (x(p) > bu(p))
        amax = bqpd_real(1e37);
      else if (x(p) < bl(p))
        amax = bl(p) - x(p);
      else
        amax = bu(p) - x(p);
    } else {
      if (x(p) < bl(p))
        amax = bqpd_real(1e37);
      else if (x(p) > bu(p))
        amax = x(p) - bu(p);
      else
        amax = x(p) - bl(p);
    }
  } else {
    amax = bu(p) - bl(p);
  }
  qqj = pj;
  if (ninf == 0) {
    if (sgs * amax >= -rp) {
      amax = -rp / sgs;
      qqj = 0;
    }
  }
  // level 1 ratio test
  ratio(nk + 1, nm, r, w, bl, bu, ls, amax, alpha, qqj, qqj1);
  // test update of f
  if (ninf == 0) {
    ff = f + alpha * (rp + bqpd_real(0.5) * alpha * sgs);
    if (ff <= fmin) {
      irep = irep + 1;
      if (irep <= nrep && iter > mpiv) {
        mode = 4;
        if (sgs > bqpd_real(0)) mode = 6;
        goto L5;
      } else {
        ifail = 1;
        for (long i = 1; i <= n; ++i)
          x(i) = std::max(std::min(x(i), bu(i)), bl(i));
        for (long j = nk + 1; j <= nm; ++j) {
          long i = std::abs(ls(j));
          if (r(i) == bqpd_real(0) && i <= n) {
            if (ls(j) >= 0)
              x(i) = bl(i);
            else
              x(i) = bu(i);
          }
        }
        return;
      }
    }
  } else {
    ff = f + alpha * rp;
    if (qqj1 == 0 && ff <= -small) {
      if (psb) lp(1) = static_cast<int>(pj + 1);
      r(p) = bqpd_real(0);
      goto L20;
    }
  }
  ishift(lcyc, ncyc2 - 1, 1);
  lcyc(ncyc2) = static_cast<int>(p);
  if (qqj == 0) {
    goto L50;
  }
  q = std::abs(ls(qqj));  // qq in Fortran
  {
    long qq = q;
    // test significance of w(qq)
    if (k == 0 && qqj != pj && std::abs(w(qq)) <= sml) {
      refine_s(ctx, A, F, p, nk, n, ls, ws + (ctx.na1 - 1), ws + (ctx.nb1 - 1),
               ws + (ctx.lu1 - 1), lws + (ctx.ll1 - 1));
      wqq = w(qq);
      sml = small;
      reset_w(A, nk + 1, nm, ls(pj) < 0, n, w, ls, ws + (ctx.na1 - 1), sml);
      if (degen) {
        for (long j = lp(2); j <= nm; ++j) {
          long i = std::abs(ls(j));
          w(i) = std::min(w(i), bqpd_real(0));
        }
      }
      if (wqq * w(qq) <= bqpd_real(0)) {
        w(qq) = bqpd_real(0);
        goto L40;
      }
      if (ctx.nup > 0 && std::abs(wqq - w(qq)) >= sgnf * std::abs(w(qq))) {
        F.refactor(ctx, A, n, nm, ws + (ctx.lu1 - 1), lws + (ctx.ll1 - 1),
                   ifail);
        if (ifail == 1) goto L98;
        if (ifail > 0) return;
      }
    }
    eqty = bu(qq) - bl(qq) <= tol;
    if (ff >= f && qqj != pj && !(psb || eqty)) {
      // potential degeneracy block at level 1
      if (k > 0) {
        qinv(qq, qqv, k, ws + (ctx.kb1 - 1), lws + (ctx.lv1 - 1));
        if (qqv > 0) goto L50;
        ztaq(ctx, A, F, qq, n, k, w, ws + (ctx.kb1 - 1), w,
             lws + (ctx.lv1 - 1), ws + (ctx.lu1 - 1), lws + (ctx.ll1 - 1));
        linf(k, ws + (ctx.kb1 - 1), zmx, pv);
        if (zmx > tol) goto L50;
      }
      if (std::abs(r(qq)) > tol ||
          (r(qq) >= bqpd_real(0) && w(qq) < bqpd_real(0))) {
        if (psb) lp(1) = static_cast<int>(pj + 1);
        r(p) = bqpd_real(0);
        goto L20;
      }
      plev = nm + 1;
      if (k == 0) {
        for (long j = nm; j >= nk + 1; --j) {
          long i = std::abs(ls(j));
          if (r(i) == bqpd_real(0)) {
            plev = plev - 1;
            { int a_=ls(j),b_=ls(plev); iexch(a_,b_); ls(j)=a_; ls(plev)=b_; }
            if (bu(i) - bl(i) > tol) r(i) = bqpd_real(1);
          }
        }
      } else {
        if (degen)
          plev = lp(2) - 1;
        else
          plev = nm;
        { int a_=ls(qqj),b_=ls(plev); iexch(a_,b_); ls(qqj)=a_; ls(plev)=b_; }
        long i = std::abs(ls(plev));
        if (bu(i) - bl(i) > tol) r(i) = bqpd_real(1);
      }
      if (mlp < 3) {
        ifail = 5;
        return;
      }
      lp(2) = static_cast<int>(plev);
      lev = 2;
      alp(1) = f;
      f = bqpd_real(0);
      qj = pj;
      q = p;
      goto L86;
    }
    df = f - ff;
    if (k > 0 && qqj != pj) goto L50;
  }

L45:
  {
    long qq = std::abs(ls(qqj));
    if (!eqty) qqq = qq;
    if (qqj != pj) {
      F.pivot(ctx, A, p, qq, n, nmi, e, ws + (ctx.lu1 - 1),
              lws + (ctx.ll1 - 1), ifail, info);
      if (ifail >= 1) {
        if (ifail >= 2) return;
        goto L98;
      }
    }
    // update f, x, and r
    {
      int lspj = ls(pj);
      setrp(psb, p <= n, alpha, x(p), bl(p), bu(p), g(p), rpu, lspj, infb, fb,
            tol);
      ls(pj) = lspj;
    }
    if (alpha > bqpd_real(0)) {
      iter = iter + 1;
      bqpd_real fff;
      update(ctx, A, n, nk + 1, nm, g, r, w, x, bl, bu, ls, alpha, n_inf, fff,
             tol);
      fff = fff + fb;
      n_inf = n_inf + infb;
      if (rpu < bqpd_real(0)) {
        fff = fff - rpu;
        n_inf = n_inf + 1;
      }
      if (ninf > 0) {
        if (n_inf < ninf) {
          ff = fff;
          gnorm = std::sqrt(scpr(bqpd_real(0), g, g, n));
          gtol = std::max(tol * gnorm, gtol);
          F.newg(ctx);
        } else {
          ff = std::min(ff, fff);
        }
        if (ff > bqpd_real(0) && ff < smallish && f >= smallish) {
          { int a_=ls(pj),b_=ls(qqj); iexch(a_,b_); ls(pj)=a_; ls(qqj)=b_; }
          mode = 6;
          goto L99;
        }
      }
    } else {
      n_inf = ninf;
    }
    f = ff;
    if (qqj == pj) {
      // opposite bound comes active
      if (ninf == 0) {
        if (kmax > 0) goto L15;
      } else if (f <= bqpd_real(0)) {
        ninf = 0;
        for (long j = nk + 1; j <= nm; ++j) {
          long i = std::abs(ls(j));
          r(i) = std::max(r(i), bqpd_real(0));
        }
        goto L10;
      } else if (n_inf < ninf) {
        ninf = n_inf;
        goto L15;
      }
      r(p) = -rp;
      goto L20;
    }
    r(p) = rpu;
    { int a_=ls(pj),b_=ls(qqj); iexch(a_,b_); ls(pj)=a_; ls(qqj)=b_; }
    if (eqty) {
      peq = peq + 1;
      { int a_=ls(peq),b_=ls(pj); iexch(a_,b_); ls(peq)=a_; ls(pj)=b_; }
      lp(1) = static_cast<int>(pj + 1);
    }
    if (ninf == 0) {
      goto L15;
    } else if (f <= bqpd_real(0)) {
      ninf = 0;
      for (long j = nk + 1; j <= nm; ++j) {
        long i = std::abs(ls(j));
        r(i) = std::max(r(i), bqpd_real(0));
      }
      goto L10;
    } else if (n_inf < ninf) {
      ninf = n_inf;
      goto L15;
    }
    goto L15;
  }

L50:
  // code for QP-like iterations
  iter = iter + 1;
  for (long i = ctx.irg1; i <= ctx.irg1 + k - 1; ++i) ws(i) = bqpd_real(0);
  if (ls(pj) >= 0)
    ws(ctx.irg1 + k) = rp + alpha * sgs;
  else
    ws(ctx.irg1 + k) = -rp - alpha * sgs;
  // update f, x, r
  f = ff;
  {
    int lspj = ls(pj);
    setrp(psb, p <= n, alpha, x(p), bl(p), bu(p), g(p), r(p), lspj, infb, fb,
          tol);
    ls(pj) = lspj;
  }
  if (alpha > bqpd_real(0)) {
    bqpd_real fftmp;
    update(ctx, A, n, nk + 1, nm, g, r, w, x, bl, bu, ls, alpha, n_inf, fftmp,
           tol);
  }
  if (k >= kmax) {
    ifail = 6;
    return;
  }
  // free constraint p
  { int a_=ls(pj),b_=ls(nk); iexch(a_,b_); ls(pj)=a_; ls(nk)=b_; }
  nk = nk - 1;
  extend(ctx, k, kmax, p, ws + (ctx.irh1 - 1), ws + (ctx.ka1 - 1),
         ws + (ctx.kb1 - 1), lws + (ctx.lv1 - 1), sgs);
  if (p > n || smx > bqpd_real(4)) {
    ztaq(ctx, A, F, pp, n, k, w, ws + (ctx.kb1 - 1), w, lws + (ctx.lv1 - 1),
         ws + (ctx.lu1 - 1), lws + (ctx.ll1 - 1));
    F.pivot(ctx, A, p, pp, n, nmi, e, ws + (ctx.lu1 - 1), lws + (ctx.ll1 - 1),
            ifail, info);
    if (ifail >= 1) {
      if (ifail >= 2) return;
      goto L98;
    }
    revise(ctx, k, kmax, ws + (ctx.irh1 - 1), ws + (ctx.irg1 - 1),
           lws + (ctx.lv1 - 1), pp, ws + (ctx.ka1 - 1), ws + (ctx.kb1 - 1),
           ws + (ctx.kc1 - 1), sgs);
  }
  if (qqj == 0) goto L15;

L60:
  // minor iteration loop
  {
    long qq = std::abs(ls(qqj));
    qinv(qq, qqv, k, ws + (ctx.kb1 - 1), lws + (ctx.lv1 - 1));
    if (qqv == 0) {
      ztaq(ctx, A, F, qq, n, k, w, ws + (ctx.kb1 - 1), w, lws + (ctx.lv1 - 1),
           ws + (ctx.lu1 - 1), lws + (ctx.ll1 - 1));
      linf(k, ws + (ctx.kb1 - 1), zmx, pv);
      if (zmx == bqpd_real(0)) goto L98;
      p = lws(ctx.lv + pv);
      F.pivot(ctx, A, p, qq, n, nmi, e, ws + (ctx.lu1 - 1),
              lws + (ctx.ll1 - 1), ifail, info);
      if (ifail >= 1) {
        if (ifail >= 2) return;
        goto L98;
      }
    } else {
      p = 0;
      pv = qqv;
      zmx = bqpd_real(1);
    }
    reduce(ctx, k, kmax, p, pv, ws + (ctx.irh1 - 1), ws + (ctx.irg1 - 1),
           lws + (ctx.lv1 - 1), ws + (ctx.ka1 - 1), ws + (ctx.kb1 - 1),
           ws + (ctx.kc1 - 1), sgs, true);
    nk = nk + 1;
    { int a_=ls(nk),b_=ls(qqj); iexch(a_,b_); ls(nk)=a_; ls(qqj)=b_; }
    if (eqty) {
      { int a_=ls(lp(1)),b_=ls(nk); iexch(a_,b_); ls(lp(1))=a_; ls(nk)=b_; }
      peq = peq + 1;
      { int a_=ls(peq),b_=ls(lp(1)); iexch(a_,b_); ls(peq)=a_; ls(lp(1))=b_; }
      lp(1) = lp(1) + 1;
    }
    if (k == 0) goto L15;
    minor_s(ctx, A, F, n, k, kmax, ws + (ctx.lu1 - 1), lws + (ctx.ll1 - 1),
            ws + (ctx.na1 - 1), ws + (ctx.irh1 - 1), ws + (ctx.ka1 - 1),
            ws + (ctx.irg1 - 1), ws + (ctx.kc1 - 1), lws + (ctx.lv1 - 1),
            nk + 1, nm, w, ls, rp, sgs);
    if (rp == bqpd_real(0) && sgs >= bqpd_real(0)) goto L15;
    signs(nk + 1, nm, false, w, ls, tol);
    if (sgs > bqpd_real(0)) {
      amax = bqpd_real(1);
    } else {
      bqpd_real t = bqpd_real(2) * (f - fmin);
      amax = t / (std::sqrt(rp * rp - t * sgs) + rp);
    }
    alpha = amax;
    qqj = 0;
    ratio(nk + 1, nm, r, w, bl, bu, ls, amax, alpha, qqj, qqj1);
    f = std::min(f - alpha * (rp - bqpd_real(0.5) * sgs * alpha), f);
    if (qqj == 0) {
      if (sgs <= bqpd_real(0) || f <= fmin) {
        irep = irep + 1;
        if (irep <= nrep && iter > mpiv) {
          mode = 4;
          if (sgs > bqpd_real(0)) mode = 6;
          goto L5;
        } else {
          ifail = 1;
          return;
        }
      } else {
        qqj = 0;
      }
    }
    {
      bqpd_real fftmp;
      update(ctx, A, n, nk + 1, nm, g, r, w, x, bl, bu, ls, alpha, n_inf,
             fftmp, tol);
    }
    if (qqj == 0) goto L15;
    rgup(ctx, k, ws + (ctx.ka1 - 1), ws + (ctx.irg1 - 1), alpha, sgs);
    // qq recomputed at top of loop
    eqty = bu(std::abs(ls(qqj))) - bl(std::abs(ls(qqj))) <= tol;
    goto L60;
  }

L80:
  // recursive code for resolving degeneracy (Wolfe's method)
  F.fbsub(ctx, A, n, 1, nk, 0, g, w, ls, ws + (ctx.lu1 - 1),
          lws + (ctx.ll1 - 1), true);
  signst(1, nk, true, r, w, e, ls, gtol);

L82:
  // psb contribution to optimality test
  for (long j = peq + 1; j <= lp(1) - 1; ++j) {
    long i = std::abs(ls(j));
    if (r(i) > bqpd_real(0)) {
      r(i) = -r(i);
      ls(j) = -ls(j);
    }
  }
  optest(peq + 1, nk, r, e, ls, rp, pj);
  if (rp == bqpd_real(0) || pj < lp(1)) {
    lev = 1;
    f = alp(1);
    for (long j = lp(2); j <= nm; ++j) r(std::abs(ls(j))) = bqpd_real(0);
    lev = 1;
    if (rp == bqpd_real(0)) goto L25;
    goto L20;
  }
  { int a_=ls(pj),b_=ls(lp(1)); iexch(a_,b_); ls(pj)=a_; ls(lp(1))=b_; }
  pj = lp(1);
  p = std::abs(ls(pj));
  major_s(ctx, A, F, p, n, k, 0, ws + (ctx.lu1 - 1), lws + (ctx.ll1 - 1),
          ws + (ctx.na1 - 1), ws + (ctx.nb1 - 1), ws + (ctx.irh1 - 1),
          ws + (ctx.ka1 - 1), ws + (ctx.kb1 - 1), ws + (ctx.kc1 - 1),
          lws + (ctx.lv1 - 1), ws, lws, lp(lev), nm, w, ls, sgs, pp, smx,
          e(p));
  signs(lp(lev), nm, ls(pj) < 0, w, ls, tol);
  // check consistency of r(p)
  rp = scpr(bqpd_real(0), g, ws + (ctx.na1 - 1), n);
  if (ls(pj) < 0) rp = -rp;
  if (std::abs(rp - r(p)) >= -sgnf * r(p)) {
    refine_s(ctx, A, F, p, nk, n, ls, ws + (ctx.na1 - 1), ws + (ctx.nb1 - 1),
             ws + (ctx.lu1 - 1), lws + (ctx.ll1 - 1));
    rp = scpr(bqpd_real(0), g, ws + (ctx.na1 - 1), n);
    if (ls(pj) < 0) rp = -rp;
    if (-rp <= gtol * e(p)) {
      r(p) = bqpd_real(0);
      goto L82;
    }
    if (std::abs(rp - r(p)) >= -sgnf * r(p)) {
      r(p) = bqpd_real(0);
      goto L82;
    }
    r(p) = rp;
  }
  rp = r(p);

L86:
  sml = smallish;

L88:
  // ratio test at higher levels
  alpha = bqpd_real(1e37);
  qqj = 0;
  for (long j = lp(lev); j <= nm; ++j) {
    long i = std::abs(ls(j));
    bqpd_real wi = w(i);
    if (wi <= bqpd_real(0)) continue;
    if (r(i) < bqpd_real(0)) continue;
    bqpd_real z = r(i) / wi;
    if (z >= alpha) continue;
    alpha = z;
    qqj = j;
  }
  if (qqj == 0) {
    for (long j = lp(lev); j <= nm; ++j) r(std::abs(ls(j))) = bqpd_real(0);
    {
      long jmn = std::max(nk + 1, (long)lp(lev - 1));
      for (long j = jmn; j <= lp(lev) - 1; ++j) {
        long i = std::abs(ls(j));
        if (i <= n)
          w(i) = ws(ctx.na + i);
        else
          w(i) = A.aiscpr(n, i - n, ws + (ctx.na1 - 1), bqpd_real(0));
      }
      signs(jmn, lp(lev) - 1, ls(pj) < 0, w, ls, tol);
    }
    lev = lev - 1;
    f = alp(lev);
    if (lev > 1) goto L86;
    degen = true;
    if (kmax != 0 && ninf == 0) goto L30;
    goto L35;
  }
  {
    long qq = std::abs(ls(qqj));
    // test significance of w(qq)
    if (std::abs(w(qq)) <= sml) {
      refine_s(ctx, A, F, p, nk, n, ls, ws + (ctx.na1 - 1), ws + (ctx.nb1 - 1),
               ws + (ctx.lu1 - 1), lws + (ctx.ll1 - 1));
      wqq = w(qq);
      sml = small;
      reset_w(A, lp(lev), nm, ls(pj) < 0, n, w, ls, ws + (ctx.na1 - 1), sml);
      if (wqq * w(qq) <= bqpd_real(0)) {
        w(qq) = bqpd_real(0);
        goto L88;
      }
      if (ctx.nup > 0 && std::abs(wqq - w(qq)) >= sgnf * std::abs(w(qq))) {
        F.refactor(ctx, A, n, nm, ws + (ctx.lu1 - 1), lws + (ctx.ll1 - 1),
                   ifail);
        if (ifail == 1) goto L98;
        if (ifail > 0) return;
      }
    }
    ff = f + alpha * rp;
    // test for equality c/s
    if (bu(qq) - bl(qq) <= tol) {
      for (long j = lp(2); j <= nm; ++j) r(std::abs(ls(j))) = bqpd_real(0);
      lev = 1;
      f = alp(1);
      ff = f;
      alpha = bqpd_real(0);
      eqty = true;
      goto L45;
    }
    if (ff >= f) {
      // potential degeneracy block at level lev
      if (r(qq) > tol) {
        r(p) = bqpd_real(0);
        goto L82;
      }
      if (lev + 2 > mlp) {
        ifail = 5;
        return;
      }
      r(qq) = bqpd_real(0);
      plev = nm + 1;
      for (long j = nm; j >= lp(lev); --j) {
        long i = std::abs(ls(j));
        if (r(i) == bqpd_real(0)) {
          plev = plev - 1;
          { int a_=ls(j),b_=ls(plev); iexch(a_,b_); ls(j)=a_; ls(plev)=b_; }
          if (bu(i) - bl(i) > tol) r(i) = bqpd_real(1);
        }
      }
      alp(lev) = f;
      f = bqpd_real(0);
      lev = lev + 1;
      lp(lev) = static_cast<int>(plev);
      goto L86;
    }
    iter = iter + 1;
    F.pivot(ctx, A, p, qq, n, nmi, e, ws + (ctx.lu1 - 1), lws + (ctx.ll1 - 1),
            ifail, info);
    if (ifail >= 1) {
      if (ifail >= 2) return;
      goto L98;
    }
    // update r and f
    for (long j = lp(lev); j <= nm; ++j) {
      long i = std::abs(ls(j));
      bqpd_real ri = r(i) - alpha * w(i);
      if (std::abs(ri) <= tol) ri = bqpd_real(0);
      r(i) = ri;
    }
    f = ff;
    // exchange a constraint
    r(p) = alpha;
    if (r(p) <= tol) r(p) = bqpd_real(0);
    { int a_=ls(pj),b_=ls(qqj); iexch(a_,b_); ls(pj)=a_; ls(qqj)=b_; }
    goto L80;
  }

L98:
  // restart sequence
  k = 0;
  nk = n;
  mode = 2;
  mres = mres + 1;
  if (ctx.iprint >= 1 && ctx.nout) *ctx.nout << "major restart # " << mres << "\n";

L99:
  if (lev > 1) f = alp(1);
  if (ninf == 0) {
    if (phase == 1 || f <= bestf - smallish * gnorm) {
      bestf = f;
      phase = 2;
      ires = 0;
    } else {
      ires = ires + 1;
    }
  } else if (phase == 1 && f < bestf - smallish * gnorm) {
    bestf = f;
    ires = 0;
  } else {
    ires = ires + 1;
  }
  if (ires <= nres) goto L3;
  ifail = 8;
  return;
}

} // namespace bqpd

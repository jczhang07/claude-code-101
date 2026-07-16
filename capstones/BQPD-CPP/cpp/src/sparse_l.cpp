// BQPD-CPP: thread-safe C++ port of BQPD.
// Original: Copyright, University of Dundee (R. Fletcher), January 1998.
// This file is an AI-assisted translation / derivative work. See ../../NOTICE.
//
// sparse_l.cpp — port of sparseL.f (sparse basis-matrix factors). L-Implicit-U
// factors with a Tarjan+spk1 sparsity ordering and a profile/skyline L stored
// as dense row-spikes in a dynamic in-array heap (newslot/erase/trim manage
// the free list; r/s are prev/next links; lastr/irow are the heap cursors).
//
// Ported line-for-line; Fortran 1-based indexing preserved via View1<>, and the
// 0-based sparse `la(0:*)` via SparseA::la(). All former COMMON state lives in
// SolverContext (ctx). `stop` malfunctions become exceptions. The sparse
// /factorc/ slot 2 is `m2` here (Fortran aliases it `nu` in some routines);
// ctx.m2 is that field and ctx.m1 = n - m2.

#include "bqpd/factorization.hpp"
#include "bqpd/util.hpp"

#include <cmath>
#include <stdexcept>
#include <string>

namespace bqpd {
namespace {

// 1-based slice helpers: at(v,k)(1) == v(k).
inline RView at(RView v, long k) { return v + (k - 1); }
inline IView at(IView v, long k) { return v + (k - 1); }

[[noreturn]] void fatal(SolverContext& ctx, const std::string& msg) {
  if (ctx.nout) *ctx.nout << msg << "\n";
  throw std::runtime_error("bqpd(sparse_l): " + msg);
}

constexpr bqpd_real kThresh = bqpd_real(0.1);
constexpr bqpd_real kGrowth = bqpd_real(10);

// ---------------------------------------------------------------------------
//  Heap helpers (row-spike storage): newslot / erase / trim  (sparseL.f)
// ---------------------------------------------------------------------------

// subroutine erase(row,lastr,irow,r,s): remove row's slot from the file
void erase(long row, int& lastr, int& irow, IView r, IView s) {
  if (r(row) == 0) {
    if (s(row) == 0) {
      irow = 0;
      lastr = 0;
      return;
    }
    irow = s(row);
    r(irow) = 0;
  } else if (s(row) == 0) {
    s(r(row)) = 0;
  } else {
    s(r(row)) = s(row);
    r(s(row)) = r(row);
  }
  if (row == lastr) lastr = irow;
}

// subroutine trim(rowi,pri,qri,q,ws): trim leading zeros off row i's slot
void trim(SolverContext& ctx, long rowi, long& pri, long& qri, IView q,
          RView ws) {
  while (true) {
    qri = qri + 1;
    pri = pri - 1;
    if (pri == 0) return;
    if (std::abs(ws(qri + 1)) <= ctx.tol) continue;  // goto 1
    q(rowi) = static_cast<int>(qri);
    return;
  }
}

// subroutine newslot(row,len,lastr,irow,p,q,r,s,ws,mxws,qr_,ifail)
// Allocate a slot of `len` reals for `row` in the heap ws(1..mxws); returns the
// previous q(row) in qr_out. igap=10 padding as in the Fortran.
void newslot(SolverContext& ctx, long row, long len, int& lastr, int& irow,
             IView p, IView q, IView r, IView s, RView ws, long mxws,
             long& qr_out, int& ifail) {
  const long igap = 10;
  ifail = 0;
  if (lastr == 0) {
    if (mxws < len) {
      if (ctx.nout) *ctx.nout << "insufficient space available for profile\n";
      ifail = 7;
    } else {
      irow = static_cast<int>(row);
      q(row) = 0;
      r(row) = 0;
      s(row) = 0;
      lastr = static_cast<int>(row);
    }
    return;
  }
  long igp = igap;
  long len_, qrow, thisr, nextr;
L1:
  len_ = len + igp;
  thisr = lastr;
L2:
  qrow = q(thisr) + p(thisr);
  nextr = s(thisr);
  if (nextr != 0) {
    if (q(nextr) >= qrow + len_) {
      goto L4;  // free slot after this row
    } else {
      thisr = nextr;
      if (thisr != lastr) goto L2;
    }
  } else {
    if (mxws - qrow >= len_) {
      goto L4;  // free slot at end of ws
    } else if (q(irow) >= len_) {
      // free slot at beginning of ws
      qrow = 0;
      thisr = 0;
      nextr = irow;
      irow = static_cast<int>(row);
      igp = 0;
      goto L4;
    }
    thisr = irow;
    if (thisr != lastr) goto L2;
  }
  // no free space: try minimum value of len
  if (igp > 0) {
    igp = 0;
    goto L1;
  }
  // compress ws
  thisr = irow;
  qrow = 0;
L3:
  rshift(at(ws, qrow + 1), p(thisr), q(thisr) - qrow);
  q(thisr) = static_cast<int>(qrow);
  qrow = qrow + p(thisr);
  if (s(thisr) != 0) {
    thisr = s(thisr);
    goto L3;
  }
  if (mxws < qrow + len_) {
    if (ctx.nout) *ctx.nout << "insufficient space available for profile\n";
    ifail = 7;
    return;
  }
  nextr = 0;  // insert at end of compressed file
L4:
  qr_out = q(row);
  q(row) = static_cast<int>(qrow + igp);
  if (p(row) > 0) {
    if (r(row) == thisr || s(row) == nextr) return;
    erase(row, lastr, irow, r, s);
  }
  lastr = static_cast<int>(row);
  r(row) = static_cast<int>(thisr);
  if (thisr > 0) s(thisr) = static_cast<int>(row);
  s(row) = static_cast<int>(nextr);
  if (nextr > 0) r(nextr) = static_cast<int>(row);
}

// ---------------------------------------------------------------------------
//  Solve internals: check_L / aqsol / eptsol
// ---------------------------------------------------------------------------

// subroutine check_L(n,d,p,ifail)
void check_L(SolverContext& ctx, long n, RView d, IView /*p*/, int& ifail) {
  ifail = 1;
  for (long k = ctx.m2 + 1; k <= n; ++k) {
    if (std::abs(d(k)) <= ctx.tol) return;
  }
  ifail = 0;
}

// subroutine aqsol(n,a,la,q,b,tn,xn,d,ws,lr,lc,li,pp,qq)  solves with B
void aqsol(SolverContext& ctx, SparseA& A, long n, long q, RView b, RView tn,
           RView xn, RView d, RView ws, IView lr, IView lc, IView li, IView pp,
           IView qq) {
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
  for (long i = n; i >= ctx.m2 + 1; --i) {
    long ir = lr(i);
    long pri = pp(ir);
    if (pri == 0) {
      xn(i) = tn(i) / d(i);
    } else {
      xn(i) = scpr(tn(i), at(ws, qq(ir) + 1), at(tn, i - pri), pri) / d(i);
    }
    A.isaipy(-xn(i), lc(i) - n, tn, n, lr, li);
  }
  for (long i = ctx.m2 + 1; i <= n; ++i) tn(i) = xn(i);
}

// subroutine eptsol(n,a,la,p,b,sn,tn,d,ws,lr,lc,li,pp,qq)  solves with B^T
void eptsol(SolverContext& ctx, SparseA& A, long n, long p, RView b, RView sn,
            RView /*tn*/, RView d, RView ws, IView lr, IView lc, IView li,
            IView pp, IView qq) {
  if (p == 0) {
    for (long i = 1; i <= ctx.m2; ++i) sn(i) = b(lr(i));
    for (long i = ctx.m2 + 1; i <= n; ++i) sn(i) = bqpd_real(0);
    for (long i = ctx.m2 + 1; i <= n; ++i) {
      long j = lc(i);
      sn(i) = -A.aiscpri(n, j - n, sn, -b(j), lr, li) / d(i);
      long ir = lr(i);
      long pri = pp(ir);
      if (pri > 0) mysaxpy(sn(i), at(ws, qq(ir) + 1), at(sn, i - pri), pri);
    }
  } else {
    for (long i = 1; i <= n; ++i) sn(i) = bqpd_real(0);
    long pr = li(p);
    if (p <= n) {
      if (pr > ctx.m2) fatal(ctx, "malfunction detected in eptsol");
      sn(pr) = bqpd_real(1);
      for (long i = ctx.m2 + 1; i <= n; ++i) {
        sn(i) = -A.aiscpri(n, lc(i) - n, sn, bqpd_real(0), lr, li) / d(i);
        long ir = lr(i);
        long pri = pp(ir);
        if (pri > 0) mysaxpy(sn(i), at(ws, qq(ir) + 1), at(sn, i - pri), pri);
      }
    } else {
      if (pr <= ctx.m2) fatal(ctx, "malfunction detected in eptsol");
      for (long i = ctx.m2 + 1; i <= n; ++i) {
        bqpd_real bi = bqpd_real(0);
        if (i == pr) bi = bqpd_real(-1);
        sn(i) = -A.aiscpri(n, lc(i) - n, sn, bi, lr, li) / d(i);
        long ir = lr(i);
        long pri = pp(ir);
        if (pri > 0) mysaxpy(sn(i), at(ws, qq(ir) + 1), at(sn, i - pri), pri);
      }
    }
  }
}

// ---------------------------------------------------------------------------
//  order: spk1 ordering on the full matrix  (sparseL.f:627)
//  Reads the sparse column structure directly through A.la()/A.values().
// ---------------------------------------------------------------------------
void order(SolverContext& ctx, SparseA& A, long n, long nu, long nc, IView lr,
           IView ls, IView li, IView p, IView q, IView r, RView ws, long mxws,
           int& ifail) {
  IView0 la = A.la();
  ifail = 0;
  if (nu == n) return;
  long nn = n - nu;
  long ii = mxws / nn;
  for (long j = 1; j <= nn; ++j) {
    long rowj = lr(j);
    p(rowj) = static_cast<int>((j - 1) * ii);
    r(rowj) = 0;
  }
  for (long j = nn + 1; j <= n; ++j) r(lr(j)) = 0;
L1:
  for (long i = nu + 1; i <= nc; ++i) {
    long coli = std::abs(ls(i));
    li(coli) = 0;
    long jp = la(0) + coli - n;
    for (long j = la(jp); j <= la(jp + 1) - 1; ++j) {
      long rowj = la(j);
      if (li(rowj) <= nn) {
        li(coli) = li(coli) + 1;
        r(rowj) = r(rowj) + 1;
        long ij = p(rowj) + r(rowj);
        if (ij > mxws) {
          ij = mxws;
          ifail = 1;
        }
        ws(ij) = static_cast<bqpd_real>(coli);
      }
    }
  }
  // check for no overlaps
  {
    long qrj = 0;
    for (long j = 1; j <= nn; ++j) {
      long rowj = lr(j);
      if (p(rowj) < qrj) ifail = 1;
      qrj = p(rowj) + r(rowj);
      q(rowj) = static_cast<int>(qrj);
      p(rowj) = p(rowj) + 1;
    }
    if (ifail == 1 || qrj > mxws) {
      qrj = 0;
      for (long j = 1; j <= nn; ++j) {
        long rowj = lr(j);
        p(rowj) = static_cast<int>(qrj);
        qrj = qrj + r(rowj);
        r(rowj) = 0;
      }
      if (qrj > mxws) {
        if (ctx.nout) *ctx.nout << "not enough space for ws in order\n";
        ifail = 7;
        return;
      }
      ifail = 0;
      goto L1;
    }
  }
  long ifirstc = nu + 1;
  long ifirstr = 1;
L2:
  // move zero-column-count columns to lhs and find minimum column count
  {
    long mcc = n;
    for (long i = ifirstc; i <= nc; ++i) {
      long coli = std::abs(ls(i));
      if (li(coli) == 0) {
        { int a_ = ls(i), b_ = ls(ifirstc); iexch(a_, b_); ls(i) = a_; ls(ifirstc) = b_; }
        li(coli) = static_cast<int>(ifirstr - 1);
        ifirstc = ifirstc + 1;
      } else {
        mcc = std::min(mcc, (long)li(coli));
      }
    }
    if (ifirstc > nc) goto L4;
    // apply tie-break rule
    long tie = 0, mccc = 0;
    for (long i = ifirstc; i <= nc; ++i) {
      long coli = std::abs(ls(i));
      if (li(coli) == mcc) {
        long ti = 0;
        long jp = la(0) + coli - n;
        for (long j = la(jp); j <= la(jp + 1) - 1; ++j) {
          long rowj = la(j);
          if (li(rowj) >= ifirstr) ti = ti + r(rowj);
        }
        if (ti > tie) {
          tie = ti;
          mccc = coli;
        }
      }
    }
    // permute rows of m-c-c column to top and update column counts
    long jp = la(0) + mccc - n;
    for (long j = la(jp); j <= la(jp + 1) - 1; ++j) {
      long rowj = la(j);
      long jr = li(rowj);
      if (jr < ifirstr) continue;  // goto 3
      if (jr > nn) continue;       // goto 3
      lr(jr) = lr(ifirstr);
      li(lr(jr)) = static_cast<int>(jr);
      lr(ifirstr) = static_cast<int>(rowj);
      li(rowj) = static_cast<int>(ifirstr);
      ifirstr = ifirstr + 1;
      for (long i = p(rowj); i <= q(rowj); ++i) {
        long coli = static_cast<long>(ws(i));
        li(coli) = li(coli) - 1;
      }
    }
    goto L2;
  }
L4:
  ifail = 0;
}

// ---------------------------------------------------------------------------
//  factor: factorize LPA=U when A is rectangular  (sparseL.f:775)
// ---------------------------------------------------------------------------
void factor(SolverContext& ctx, SparseA& A, long n, long nm, long nu, long nc,
            RView e, IView ls, RView sn, RView tn, RView un, RView xn, IView lr,
            IView lc, IView li, IView mao, IView p, IView q, IView r, IView s,
            RView ws, long mxws, RView d, int& ifail) {
  ctx.nup = 0;
  ctx.lastr = 0;
  ctx.irow = 0;
  for (long i = 1; i <= n; ++i) p(i) = 0;
  ctx.m1 = 0;
  long tl = 1;
  for (long ii = nu + 1; ii <= nc; ++ii) {
    long coli = std::abs(ls(ii));
    long tu = li(coli);
    for (long i = 1; i <= n; ++i) tn(i) = bqpd_real(0);
    A.iscatter(coli - n, li, tn, n);
    for (long i = ctx.m1; i >= 1; --i) {
      long rowi = lr(i);
      long pri = p(rowi);
      if (pri == 0) {
        xn(i) = tn(i) / d(i);
      } else {
        xn(i) = scpr(tn(i), at(ws, q(rowi) + 1), at(tn, i - pri), pri) / d(i);
      }
      A.isaipy(-xn(i), lc(i) - n, tn, n, lr, li);
    }
    for (long i = 1; i <= ctx.m1; ++i) tn(i) = xn(i);
    long m1p = ctx.m1 + 1;
    // threshold pivot selection
    bqpd_real z;
    long iz;
    linf(tu - ctx.m1, at(tn, m1p), z, iz);
    if (z <= ctx.tol) {
      li(coli) = 0;
      continue;  // goto 2
    }
    bqpd_real zz = std::max(ctx.tol, z * kThresh);
    for (long i = tl; i <= tu; ++i) q(lr(i)) = static_cast<int>(m1p);
    iz = iz + ctx.m1;
    long qri = 0;
    if (iz < tl) {
      z = bqpd_real(0);
      qri = m1p;
      for (long j = m1p; j <= tu; ++j) {
        bqpd_real tnj = std::abs(tn(j));
        if (tnj >= zz) {
          long qrj = q(lr(j));
          if (qrj == qri) {
            if (tnj > z) {
              z = tnj;
              iz = j;
            }
          } else if (qrj > qri) {
            z = tnj;
            iz = j;
            qri = qrj;
          }
        }
      }
    }
    tl = tu + 1;
    if (iz > m1p) {
      rexch(tn(m1p), tn(iz));
      { int a_ = lr(m1p), b_ = lr(iz); iexch(a_, b_); lr(m1p) = a_; lr(iz) = b_; }
      li(lr(m1p)) = static_cast<int>(m1p);
      li(lr(iz)) = static_cast<int>(iz);
    }
    long rowp = lr(m1p);
    // reset q values
    long qrp = q(rowp);
    for (long i = m1p + 1; i <= tu; ++i) {
      if (std::abs(tn(i)) > ctx.tol) {
        long rowi = lr(i);
        if (qrp < q(rowi)) q(rowi) = static_cast<int>(qrp);
      }
    }
    bqpd_real tnp = tn(m1p);
    for (long i = 1; i <= n; ++i) sn(i) = bqpd_real(0);
    sn(m1p) = bqpd_real(1);
    for (long i = 1; i <= ctx.m1; ++i) {
      sn(i) = -A.aiscpri(n, lc(i) - n, sn, bqpd_real(0), lr, li) / d(i);
      long rowi = lr(i);
      long pri = p(rowi);
      if (pri > 0) mysaxpy(sn(i), at(ws, q(rowi) + 1), at(sn, i - pri), pri);
    }
    // update steepest edge coefficients
    bqpd_real ep = e(rowp);
    e(rowp) = bqpd_real(0);
    bqpd_real eq = bqpd_real(2) / ep;
    for (long i = 1; i <= n; ++i) un(i) = eq * sn(i);
    for (long i = ctx.m1; i >= 1; --i) {
      long rowi = lr(i);
      long pri = p(rowi);
      if (pri == 0) {
        xn(i) = un(i) / d(i);
      } else {
        xn(i) = scpr(un(i), at(ws, q(rowi) + 1), at(un, i - pri), pri) / d(i);
      }
      A.isaipy(-xn(i), lc(i) - n, un, n, lr, li);
    }
    for (long i = 1; i <= ctx.m1; ++i) un(i) = xn(i);
    eq = ep / tnp;
    for (long i = 1; i <= nm; ++i) {
      if (e(i) > bqpd_real(0)) {
        long j = li(i);
        bqpd_real ei = e(i);
        bqpd_real wi = tn(j) * eq;
        bqpd_real awi = std::abs(wi);
        if (ei >= awi) {
          wi = wi / ei;
          e(i) = std::max(ctx.emin,
                          ei * std::sqrt(std::max(bqpd_real(0),
                                                  bqpd_real(1) +
                                                      wi * (wi - un(j) / ei))));
        } else {
          wi = ei / wi;
          e(i) = std::max(ctx.emin,
                          awi * std::sqrt(std::max(bqpd_real(0),
                                                   bqpd_real(1) +
                                                       wi * (wi - un(j) / ei))));
        }
      }
    }
    e(coli) = std::max(ctx.emin, std::abs(eq));
    long j;
    for (j = qrp; j <= ctx.m1; ++j) {
      if (std::abs(sn(j)) > ctx.tol) goto L1;
    }
    j = m1p;
  L1:;
    long pri = m1p - j;
    if (pri > 0) {
      long qr_out;
      long islot;
      { int ifl = 0;
        newslot(ctx, rowp, pri, ctx.lastr, ctx.irow, p, q, r, s, ws, mxws,
                qr_out, ifl);
        if (ifl > 0) { ifail = ifl; return; }
        (void)islot; }
      p(rowp) = static_cast<int>(pri);
      long i = q(rowp);
      for (long jj = j; jj <= ctx.m1; ++jj) {
        i = i + 1;
        ws(i) = sn(jj);
      }
    }
    ctx.m1 = static_cast<int>(m1p);
    ls(ctx.m1) = ls(ii);
    lc(ctx.m1) = static_cast<int>(coli);
    li(coli) = ctx.m1;
    d(ctx.m1) = tnp;
  }
  // complete ls and reorder lr, lc and d
  for (long i = ctx.m1 + 1; i <= n; ++i) ls(i) = lr(i);
  {
    long j = n;
    for (long i = 1; i <= nm; ++i) {
      if (e(i) == bqpd_real(0)) {
        j = j + 1;
        ls(j) = static_cast<int>(i);
      }
    }
  }
  ctx.m2 = static_cast<int>(n - ctx.m1);
  for (long i = n; i >= ctx.m2 + 1; --i) {
    lc(i) = lc(i - ctx.m2);
    li(lc(i)) = static_cast<int>(i);
    lr(i) = lr(i - ctx.m2);
    li(lr(i)) = static_cast<int>(i);
    d(i) = d(i - ctx.m2);
  }
  for (long i = 1; i <= ctx.m2; ++i) {
    lr(i) = ls(ctx.m1 + i);
    li(lr(i)) = static_cast<int>(i);
  }
  // reset mao
  long ilast = n;
  long iimin = ilast;
  for (long i = ilast; i >= ctx.m2 + 1; --i) {
    mao(i) = static_cast<int>(ilast);
    iimin = std::min(iimin, i - p(lr(i)));
    if (iimin == i) ilast = i - 1;
  }
  ifail = 0;
}

// ---------------------------------------------------------------------------
//  re_order: Tarjan transversal + strong components + spk1  (sparseL.f:1017)
//  Fortran passes la->la(1) (row indices, 1-based) and point->la(la(0))
//  (0-based column pointers). We reconstruct both from A:
//    la_row(j)  == Fortran la(j)   = row index of nonzero j   (via A.la())
//    point(ip)  == Fortran la(la(0)+ip)  = start of column ip  (0-based)
//  In sparseL /factorc/ slot 2 is `nu` here (== ctx.m2).
// ---------------------------------------------------------------------------
void re_order(SolverContext& ctx, SparseA& A, long n, long nm, IView lr,
              IView lc, IView li, IView mao, IView p, IView q, IView r, IView s,
              IView t, RView ws, long mxws, int& ifail) {
  IView0 la = A.la();
  const long la0 = la(0);
  // point(ip) == Fortran la(la(0)+ip): column-pointer block, 0-based ip.
  auto point = [&](long ip) -> long { return la(la0 + ip); };
  // la_row(j) == Fortran la(j): row index of nonzero j (1-based j).
  auto la_row = [&](long j) -> long { return la(j); };
  const long nu = ctx.m2;  // sparse /factorc/ alias (re_order does not change it)

  if (nu == n) {
    ifail = 0;
    return;
  }
  // transversal search
  bool backtrack;
  long istack, inode, nodec, nodec_n, lap, nextr, inext;
  for (long iq = nu + 1; iq <= n; ++iq) {
    backtrack = false;
    istack = nu;
    inode = iq;
    nodec = lc(inode);
    nodec_n = nodec - n;
    lap = point(nodec_n + 1) - point(nodec_n);
    // look-ahead loop
  L1:
    lap = lap - 1;
    nextr = la_row(point(nodec_n) + lap);
    inext = li(nextr);
    if (inext >= iq) goto L4;
    if (lap > 0) goto L1;
    li(nodec) = 0;
  L2:
    t(inode) = static_cast<int>(point(nodec_n + 1) - point(nodec_n));
  L3:
    // examine successor nodes
    if (t(inode) == 0) {
      if (istack == nu) {
        ifail = 1;
        return;
      }
      istack = istack - 1;
      backtrack = true;
      if (istack == nu) {
        inode = iq;
      } else {
        inode = mao(istack);
      }
      nodec = lc(inode);
      nodec_n = nodec - n;
      goto L3;
    }
    t(inode) = t(inode) - 1;
    nextr = la_row(point(nodec_n) + t(inode));
    inext = li(nextr);
    if (inext <= nu) goto L3;
    if (t(inext) >= 0) goto L3;
    // extend depth first search
    inode = inext;
    istack = istack + 1;
    mao(istack) = static_cast<int>(inode);
    nodec = lc(inode);
    nodec_n = nodec - n;
    lap = li(nodec);
    if (lap == 0) goto L2;
    goto L1;
  L4:
    li(nodec) = static_cast<int>(lap);
    // perform row permutation
    lr(inext) = lr(iq);
    li(lr(inext)) = static_cast<int>(inext);
    inode = iq;
    for (long i = nu + 1; i <= istack; ++i) {
      inext = mao(i);
      lr(inode) = lr(inext);
      li(lr(inode)) = static_cast<int>(inode);
      inode = inext;
    }
    lr(inode) = static_cast<int>(nextr);
    li(nextr) = static_cast<int>(inode);
    t(iq) = -1;
    if (backtrack || istack > nu + 1) {
      for (long i = nu + 1; i <= iq - 1; ++i) t(i) = -1;
    }
  }

  // tarjan ordering
  for (long i = 1; i <= n; ++i) {
    q(i) = 0;
    r(i) = 0;
  }
  // reset li and pair off columns with rows
  for (long i = nu + 1; i <= n; ++i) {
    nodec = lc(i);
    li(nodec) = static_cast<int>(i);
    t(lr(i)) = static_cast<int>(nodec);
    s(i) = 0;
  }
  for (long i = nu + 1; i <= n; ++i) {
    long noder = lr(i);
    nodec = t(noder);
    lc(noder) = static_cast<int>(point(nodec - n + 1) - point(nodec - n));
    li(nodec) = -1;
  }
  long ifath = nu;
  istack = n + 1;
  long noder, nextc, mx, ir, iqq;
L10:
  istack = istack - 1;
  inode = istack;
  noder = lr(inode);
  if (lc(noder) == 0) fatal(ctx, "malfunction: zero length");
  nodec = t(noder);
L11:
  li(nodec) = lc(noder);
  mao(inode) = static_cast<int>(istack);
L12:
  if (li(nodec) == 0) {
  L13:
    if (inode == n) goto L14;
    inext = inode + 1;
    nextr = lr(inext);
    if (mao(inode) < mao(inext)) goto L14;
    inode = inext;
    noder = nextr;
    nodec = t(noder);
    if (li(nodec) == 0) goto L13;
    goto L12;
  }
  // examine successors of current node
  li(nodec) = li(nodec) - 1;
  nextr = la_row(point(nodec - n) + li(nodec));
  inext = li(nextr);
  if (inext <= ifath) goto L12;
  q(nextr) = q(nextr) + 1;
  nextc = t(nextr);
  if (li(nextc) >= 0) {
    mx = mao(inext);
    if (mao(inode) >= mx) goto L12;
    for (long j = istack; j <= n; ++j) {
      if (mao(j) == mx) goto L12;
      mao(j) = static_cast<int>(mx);
    }
    fatal(ctx, "malfunction");
  }
  nodec = nextc;
  noder = nextr;
  istack = istack - 1;
  inode = istack;
  lr(inext) = lr(inode);
  li(lr(inext)) = static_cast<int>(inext);
  lr(inode) = static_cast<int>(noder);
  li(noder) = static_cast<int>(inode);
  goto L11;
L14:
  // shift forward strong component
  inext = istack - 1;
  ir = inode - inext;
  for (long j = istack; j <= inode; ++j) mao(j) = lr(j);
  for (long j = inext + ir; j >= ifath + 1 + ir; --j) {
    lr(j) = lr(j - ir);
    li(lr(j)) = static_cast<int>(j);
  }
  mx = ifath + ir;
  iqq = inext - ifath;
  ifath = ifath + 1;
  for (long j = ifath; j <= mx; ++j) {
    lr(j) = mao(j + iqq);
    li(lr(j)) = static_cast<int>(j);
    mao(j) = static_cast<int>(mx);
  }
  istack = inode + 1;
  ifath = mx;
  if (istack <= n) {
    inode = istack;
    noder = lr(inode);
    nodec = t(noder);
    nodec_n = nodec - n;
    goto L12;
  }
  if (ifath < n) goto L10;
  // end of tarjan process; reset lc and li
  for (long i = nu + 1; i <= n; ++i) {
    lc(i) = t(lr(i));
    li(lc(i)) = static_cast<int>(i);
  }
  // set up pointers for row-wise sparse structure
  p(1) = 1;
  for (long i = 1; i <= n - 1; ++i) {
    p(i + 1) = p(i) + q(i);
    q(i) = p(i) - 1;
  }
  if (p(n) + q(n) > mxws) {
    ifail = 7;
    if (ctx.nout)
      *ctx.nout << "BQPD: increase mxws by " << (p(n) + q(n) - mxws) << "\n";
    return;
  }
  q(n) = p(n) - 1;
  long i = nu + 1;
L20:
  if (i == mao(i)) {
    t(i) = static_cast<int>(i);
  } else {
    // spk1 ordering on tarjan block: set row and column counts
    for (long inode = i; inode <= mao(i); ++inode) {
      nodec = lc(inode);
      for (long j = point(nodec - n); j <= point(nodec - n + 1) - 1; ++j) {
        noder = la_row(j);
        if (li(noder) >= i) {
          q(noder) = q(noder) + 1;
          ws(q(noder)) = static_cast<bqpd_real>(nodec);
          s(inode) = s(inode) + 1;
        }
      }
    }
    // find minimum-column-count column
    long mcc = n;
    for (long inode = i; inode <= mao(i); ++inode) {
      noder = lr(inode);
      r(noder) = q(noder) - p(noder) + 1;
      mcc = std::min(mcc, (long)s(inode));
    }
    // check for fully dense block
    if (mcc > mao(i) - i) {
      for (long inode = i; inode <= mao(i); ++inode) t(inode) = mao(i);
      goto L22;
    }
    // determine spk1 ordering
    long ifirstr = i;
    long ifirstc = i;
  L21:
    // apply tie-break rule
    {
      long tie = 0, mccc = 0;
      for (long inode = ifirstc; inode <= mao(i); ++inode) {
        if (s(inode) == mcc) {
          long ncc = lc(inode) - n;
          long ti = 0;
          for (long j = point(ncc); j <= point(ncc + 1) - 1; ++j) {
            noder = la_row(j);
            if (li(noder) >= ifirstr) ti = ti + r(noder);
          }
          if (ti > tie) {
            tie = ti;
            mccc = ncc;
          }
        }
      }
      // permute rows of m-c-c column to top and update column counts
      for (long j = point(mccc); j <= point(mccc + 1) - 1; ++j) {
        noder = la_row(j);
        ir = li(noder);
        if (ir >= ifirstr) {
          lr(ir) = lr(ifirstr);
          li(lr(ir)) = static_cast<int>(ir);
          lr(ifirstr) = static_cast<int>(noder);
          li(noder) = static_cast<int>(ifirstr);
          ifirstr = ifirstr + 1;
          for (long ii = p(noder); ii <= q(noder); ++ii) {
            long inode = li(static_cast<long>(ws(ii)));
            s(inode) = s(inode) - 1;
          }
        }
      }
      // move zero-column-count columns to lhs and find minimum column count
      mcc = n;
      for (long inode = ifirstc; inode <= mao(i); ++inode) {
        if (s(inode) == 0) {
          nodec = lc(inode);
          lc(inode) = lc(ifirstc);
          li(lc(inode)) = static_cast<int>(inode);
          lc(ifirstc) = static_cast<int>(nodec);
          li(nodec) = static_cast<int>(ifirstc);
          s(inode) = s(ifirstc);
          t(ifirstc) = static_cast<int>(ifirstr - 1);
          ifirstc = ifirstc + 1;
        } else {
          mcc = std::min(mcc, (long)s(inode));
        }
      }
      if (ifirstc < mao(i)) goto L21;
    }
  }
L22:
  i = mao(i) + 1;
  if (i <= n) goto L20;
  ifail = 0;
  (void)nm;
}

// ---------------------------------------------------------------------------
//  re_factor: factorize LPA=U from the re_order ordering  (sparseL.f:1449)
// ---------------------------------------------------------------------------
void re_factor(SolverContext& ctx, SparseA& A, long n, long nm, IView lr,
               IView lc, IView li, IView mao, IView p, IView q, IView r, IView s,
               IView t, RView ws, long mxws, RView d, int& ifail) {
  ctx.nup = 0;
  ctx.lastr = 0;
  ctx.irow = 0;
  for (long i = 1; i <= n; ++i) p(i) = 0;
  if (ctx.m1 == 0) return;
  long nu = ctx.m2;
  long i = nu + 1;
L1:
  if (i == mao(i)) {
    d(i) = A.aij(lr(i), lc(i) - n);
    if (d(i) == bqpd_real(0)) d(i) = ctx.eps;
  } else {
    for (long inode = i; inode <= mao(i) - 1; ++inode) {
      long nodec = lc(inode) - n;
      long im = inode - 1;
      // form L.a_q
      bqpd_real z = bqpd_real(0);
      for (long j = inode; j <= t(inode); ++j) {
        long rowj = lr(j);
        long prj = p(rowj);
        if (prj > 0) {
          d(j) = A.aiscpri2(rowj, nodec, at(ws, q(rowj) + 1), bqpd_real(1), im,
                            prj, li);
        } else {
          d(j) = A.aij(rowj, nodec);
        }
        z = std::max(z, std::abs(d(j)));
      }
      // threshold pivot selection
      bqpd_real zz = z * kThresh;
      z = bqpd_real(0);
      long pri = n, iz = inode;
      for (long j = inode; j <= t(inode); ++j) {
        bqpd_real dj = std::abs(d(j));
        if (dj >= zz) {
          long prj = p(lr(j));
          if (prj == pri) {
            if (dj > z) {
              z = dj;
              iz = j;
            }
          } else if (prj < pri) {
            z = dj;
            iz = j;
            pri = prj;
          }
        }
      }
      if (iz > inode) {
        rexch(d(inode), d(iz));
        { int a_ = lr(inode), b_ = lr(iz); iexch(a_, b_); lr(inode) = a_; lr(iz) = b_; }
        li(lr(iz)) = static_cast<int>(iz);
        li(lr(inode)) = static_cast<int>(inode);
      }
      if (d(inode) == bqpd_real(0)) d(inode) = ctx.eps;
      // update L
      long qri = q(lr(inode));
      bqpd_real zzz = -d(inode);
      for (long j = inode + 1; j <= t(inode); ++j) {
        bqpd_real zj = d(j) / zzz;
        long rowj = lr(j);
        long prj = p(rowj);
        long qrj = q(rowj);
        long len;
        if (prj == 0) {
          len = 0;
        } else if (s(rowj) == 0) {
          len = mxws - qrj;
        } else {
          len = q(s(rowj)) - qrj;
        }
        if (std::abs(zj) <= ctx.tol) {
          // special case of a zero multiplier
          if (prj == 0) continue;  // goto 2
          long len_ = prj + 1;
          if (len_ > len) {
            long qr_out;
            newslot(ctx, rowj, len_, ctx.lastr, ctx.irow, p, q, r, s, ws, mxws,
                    qr_out, ifail);
            if (ifail > 0) return;
            long qrj_ = q(rowj);
            for (long k = 1; k <= prj; ++k) ws(qrj_ + k) = ws(qrj + k);
            ws(qrj_ + len_) = zj;
          } else {
            ws(qrj + len_) = zj;
          }
          p(rowj) = static_cast<int>(len_);
          continue;  // goto 2
        }
        long len_ = std::max(pri, prj) + 1;
        if (len_ > len || pri > prj) {
          // create a new slot and use saxpyz
          long qr_out;
          newslot(ctx, rowj, len_, ctx.lastr, ctx.irow, p, q, r, s, ws, mxws,
                  qr_out, ifail);
          if (ifail > 0) return;
          long qrj_ = q(rowj);
          long lenn = prj - pri;
          if (lenn >= 0) {
            for (long k = 1; k <= lenn; ++k) ws(qrj_ + k) = ws(qrj + k);
            lenn = lenn + 1;
            saxpyz(zj, at(ws, qri + 1), at(ws, qrj + lenn), at(ws, qrj_ + lenn),
                   len_ - lenn);
          } else {
            lenn = -lenn;
            for (long k = 1; k <= lenn; ++k) ws(qrj_ + k) = zj * ws(qri + k);
            lenn = lenn + 1;
            saxpyz(zj, at(ws, qri + lenn), at(ws, qrj + 1), at(ws, qrj_ + lenn),
                   len_ - lenn);
          }
          ws(qrj_ + len_) = zj;
        } else {
          // saxpy in-situ
          if (pri > 0)
            mysaxpy(zj, at(ws, qri + 1), at(ws, qrj + prj - pri + 1), pri);
          ws(qrj + len_) = zj;
        }
        p(rowj) = static_cast<int>(len_);
      }
    }
    long inode = mao(i);
    long noder = lr(inode);
    long pri = p(noder);
    if (pri > 0) {
      d(inode) = A.aiscpri2(noder, lc(inode) - n, at(ws, q(noder) + 1),
                            bqpd_real(1), inode - 1, pri, li);
    } else {
      d(inode) = A.aij(noder, lc(inode) - n);
    }
    if (d(inode) == bqpd_real(0)) d(inode) = ctx.eps;
  }
  i = mao(i) + 1;
  if (i <= n) goto L1;
  ctx.mp = -1;
  ctx.mq = -1;
  ifail = 0;
  (void)nm;
}

// ---------------------------------------------------------------------------
//  update_L: Fletcher-Matthews update of L when column p leaves, q enters
//  (sparseL.f:1689). Uses accum_t for l11/l21 (Fortran `double precision`).
// ---------------------------------------------------------------------------
void update_L(SolverContext& ctx, SparseA& A, long pp, long qq, long n, long nm,
              IView lr, IView lc, IView li, IView mao, IView p, IView q, IView r,
              IView s, RView ws, long mxws, RView d, RView sn, int& ifail) {
  // ctx.m2 is the sparse `nu`. Use a local copy synced back to ctx at the end.
  long nu_ = ctx.m2;
  ctx.nup = ctx.nup + 1;
  long ilast, qqq;
  accum_t l11 = 0, l21 = 0;
  bqpd_real ss = 0;
  if (qq > n) {
    ilast = nu_;
    IView0 la = A.la();
    long jp = la(0) + qq - n;
    for (long j = la(jp); j <= la(jp + 1) - 1; ++j) {
      long ip = li(la(j));
      if (ip > nu_) ilast = std::max(ilast, (long)mao(ip));
    }
    qqq = qq;
  } else {
    // row flma procedure to remove row qq
    long iq = li(qq);
    if (iq <= nu_) fatal(ctx, "malfunction in update_L");
    ilast = mao(iq);
    l11 = 1.0;
    bqpd_real u11 = d(iq);
    ss = -sn(iq);
    nu_ = nu_ + 1;
    for (long i = iq; i >= nu_ + 1; --i) {
      lr(i) = lr(i - 1);
      li(lr(i)) = static_cast<int>(i);
      sn(i) = sn(i - 1);
      d(i) = d(i - 1);
    }
    lr(nu_) = static_cast<int>(qq);
    li(qq) = static_cast<int>(nu_);
    // update mao
    long jm;
    for (jm = iq - 1; jm >= nu_; --jm) {
      if (mao(jm) < ilast) goto L5;
    }
    jm = nu_ - 1;
  L5:
    for (long j = jm; j >= nu_; --j) mao(j + 1) = mao(j) + 1;
    long prq = p(qq);
    long qrq = 0;
    if (prq > 0) qrq = q(qq);
    for (long i = iq + 1; i <= ilast; ++i) {
      long im = i - 1;
      long rowi = lr(i);
      long pri = p(rowi);
      bqpd_real u22 = d(i);
      bqpd_real u12;
      if (prq > 0) {
        u12 = A.aiscpri2(qq, lc(i) - n, at(ws, qrq + 1),
                         static_cast<bqpd_real>(l11), im, prq, li);
      } else {
        u12 = static_cast<bqpd_real>(l11) * A.aij(qq, lc(i) - n);
      }
      if (std::abs(u12) <= ctx.tol) u12 = bqpd_real(0);
      long qri = 0;
      if (pri > 0) {
        qri = q(rowi);
        long is = im - iq;
        long ii = pri - is;
        if (ii <= 0) {
          l21 = 0.0;
        } else {
          l21 = ws(qri + ii);
          if (std::abs(l21) <= ctx.tol) l21 = 0.0;
          if (ii == 1) {
            trim(ctx, rowi, pri, qri, q, ws);
            if (pri == 0) erase(rowi, ctx.lastr, ctx.irow, r, s);
            long qr_;
            if (s(rowi) == 0)
              qr_ = mxws;
            else
              qr_ = q(s(rowi));
            if (qri + pri >= qr_) {
              rshift(at(ws, qri), pri, 1);
              qri = qri - 1;
              q(rowi) = static_cast<int>(qri);
            }
          } else {
            pri = pri - 1;
            rshift(at(ws, qri + ii), is, 1);
          }
        }
        p(rowi) = static_cast<int>(pri);
      } else {
        l21 = 0.0;
      }
      // l11,l21 are accum_t (Fortran `double precision`): keep rr and del in
      // double until the stability test, matching the Fortran evaluation order.
      accum_t rr_acc = -l21 / l11;
      bqpd_real rr = static_cast<bqpd_real>(rr_acc);
      bqpd_real del = static_cast<bqpd_real>(rr_acc * u12 + u22);
      bqpd_real test = std::abs(rr) * std::max(std::abs(u11), std::abs(u22));
      long is = pri - prq;
      if (is < 0) test = test * kGrowth;
      if (u12 == bqpd_real(0) && is > 0) test = test * kThresh;
      if (std::abs(del) <= test) {
        // no-perm operation for row flma
        if (is > 0) {
          long pr_ = prq;
          prq = pri + 1;
          long qr_;
          newslot(ctx, qq, prq, ctx.lastr, ctx.irow, p, q, r, s, ws, mxws, qr_,
                  ifail);
          if (ifail > 0) return;
          qrq = q(qq);
          qri = q(rowi);
          rshift(at(ws, qrq + 1), pri, qri - qrq);
          mysaxpy(rr, at(ws, qr_ + 1), at(ws, qri + is + 1), pr_);
        } else {
          if (prq == 0) {
            erase(rowi, ctx.lastr, ctx.irow, r, s);
            p(rowi) = 0;
            long qr_;
            newslot(ctx, qq, 1, ctx.lastr, ctx.irow, p, q, r, s, ws, mxws, qr_,
                    ifail);
            if (ifail > 0) return;
            prq = 1;
            qrq = q(qq);
          } else {
            is = -is;
            for (long j = 1; j <= is; ++j) ws(qrq + j) = rr * ws(qrq + j);
            if (pri > 0) {
              saxpyx(rr, at(ws, qrq + is + 1), at(ws, qri + 1), pri);
            } else {
              long qr_;
              newslot(ctx, rowi, 1, ctx.lastr, ctx.irow, p, q, r, s, ws, mxws,
                      qr_, ifail);
              if (ifail > 0) return;
              qri = q(rowi);
              qrq = q(qq);
            }
            if (std::abs(ws(qrq + 1)) <= ctx.tol) trim(ctx, qq, prq, qrq, q, ws);
            // rename qq as rowi and vice-versa
            if (qri < qrq) {
              if (s(rowi) == qq) {
                r(qq) = r(rowi);
                r(rowi) = static_cast<int>(qq);
                s(rowi) = s(qq);
                s(qq) = static_cast<int>(rowi);
              } else {
                { int a_ = r(qq), b_ = r(rowi); iexch(a_, b_); r(qq) = a_; r(rowi) = b_; }
                { int a_ = s(qq), b_ = s(rowi); iexch(a_, b_); s(qq) = a_; s(rowi) = b_; }
                r(s(qq)) = static_cast<int>(qq);
                s(r(rowi)) = static_cast<int>(rowi);
              }
              if (r(qq) > 0) {
                s(r(qq)) = static_cast<int>(qq);
              } else {
                ctx.irow = static_cast<int>(qq);
              }
              if (s(rowi) > 0) r(s(rowi)) = static_cast<int>(rowi);
            } else {
              if (s(qq) == rowi) {
                r(rowi) = r(qq);
                r(qq) = static_cast<int>(rowi);
                s(qq) = s(rowi);
                s(rowi) = static_cast<int>(qq);
              } else {
                { int a_ = r(rowi), b_ = r(qq); iexch(a_, b_); r(rowi) = a_; r(qq) = b_; }
                { int a_ = s(rowi), b_ = s(qq); iexch(a_, b_); s(rowi) = a_; s(qq) = b_; }
                r(s(rowi)) = static_cast<int>(rowi);
                s(r(qq)) = static_cast<int>(qq);
              }
              if (r(rowi) > 0) {
                s(r(rowi)) = static_cast<int>(rowi);
              } else {
                ctx.irow = static_cast<int>(rowi);
              }
              if (s(qq) > 0) r(s(qq)) = static_cast<int>(qq);
            }
            { long a_ = pri, b_ = prq; std::swap(a_, b_); pri = a_; prq = b_; }
            { long a_ = qri, b_ = qrq; std::swap(a_, b_); qri = a_; qrq = b_; }
            { int a_ = q(rowi), b_ = q(qq); iexch(a_, b_); q(rowi) = a_; q(qq) = b_; }
            if (pri == 0) erase(rowi, ctx.lastr, ctx.irow, r, s);
            prq = prq + 1;
          }
        }
        p(rowi) = static_cast<int>(pri);
        p(qq) = static_cast<int>(prq);
        ws(qrq + prq) = bqpd_real(1);
        d(i) = rr * u11;
        u11 = u22;
        l11 = l21;
      } else {
        // perm operation for row flma
        if (rr != bqpd_real(0)) {
          if (is >= 0) {
            if (prq > 0) {
              mysaxpy(rr, at(ws, qrq + 1), at(ws, qri + is + 1), prq);
              if (std::abs(ws(qri + 1)) <= ctx.tol)
                trim(ctx, rowi, pri, qri, q, ws);
              if (pri == 0) erase(rowi, ctx.lastr, ctx.irow, r, s);
            }
            is = pri - prq;
          } else {
            long pr_ = pri;
            pri = prq;
            long qr_;
            newslot(ctx, rowi, pri, ctx.lastr, ctx.irow, p, q, r, s, ws, mxws,
                    qr_, ifail);
            if (ifail > 0) return;
            qrq = q(qq);
            qri = q(rowi);
            is = -is;
            for (long j = 1; j <= is; ++j) ws(qri + j) = rr * ws(qrq + j);
            saxpyz(rr, at(ws, qrq + is + 1), at(ws, qr_ + 1), at(ws, qri + is + 1),
                   pr_);
            is = 0;
          }
        }
        p(rowi) = static_cast<int>(pri);
        if (u12 != bqpd_real(0)) {
          u12 = -u12 / del;
          if (is > 0) {
            long pr_ = prq;
            prq = pri + 1;
            long qr_;
            newslot(ctx, qq, prq, ctx.lastr, ctx.irow, p, q, r, s, ws, mxws, qr_,
                    ifail);
            if (ifail > 0) return;
            qrq = q(qq);
            qri = q(rowi);
            for (long j = 1; j <= is; ++j) ws(qrq + j) = u12 * ws(qri + j);
            saxpyz(u12, at(ws, qri + is + 1), at(ws, qr_ + 1), at(ws, qrq + is + 1),
                   pr_);
            ws(qrq + prq) = u12;
            goto L7;
          } else {
            if (pri > 0) {
              is = -is;
              mysaxpy(u12, at(ws, qri + 1), at(ws, qrq + is + 1), pri);
              if (std::abs(ws(qrq + 1)) <= ctx.tol) {
                trim(ctx, qq, prq, qrq, q, ws);
                if (prq == 0) erase(qq, ctx.lastr, ctx.irow, r, s);
                p(qq) = static_cast<int>(prq);
              }
            }
          }
        }
        if (prq > 0 || u12 != bqpd_real(0)) {
          long len;
          if (prq == 0)
            len = 0;
          else if (s(qq) == 0)
            len = mxws - qrq;
          else
            len = q(s(qq)) - qrq;
          if (len == prq) {
            long qr_;
            newslot(ctx, qq, prq + 1, ctx.lastr, ctx.irow, p, q, r, s, ws, mxws,
                    qr_, ifail);
            if (ifail > 0) return;
            qrq = q(qq);
            qri = q(rowi);
            rshift(at(ws, qrq + 1), prq, qr_ - qrq);
          }
          prq = prq + 1;
          ws(qrq + prq) = u12;
        }
      L7:
        p(rowi) = static_cast<int>(pri);
        p(qq) = static_cast<int>(prq);
        d(i) = del;
        u11 = u11 * u22 / del;
        { int a_ = lc(i), b_ = lc(im); iexch(a_, b_); lc(i) = a_; lc(im) = b_; }
      }
    }
    if (prq > 0) {
      mysaxpy(static_cast<bqpd_real>(ss / l11), at(ws, qrq + 1),
              at(sn, ilast - prq + 1), prq);
      erase(qq, ctx.lastr, ctx.irow, r, s);
      p(qq) = 0;
    }
    qqq = lc(ilast);
    for (long i = ilast; i >= nu_ + 1; --i) {
      lc(i) = lc(i - 1);
      li(lc(i)) = static_cast<int>(i);
    }
  }
  // ---- second phase: remove column pp, restore triangular form -----------
  long ip = li(pp);
  long iout, rowim, prim, qrim = 0;
  if (pp > n) {
    li(pp) = 0;
    if (pp == qqq) goto L30;
    if (ip <= nu_) fatal(ctx, "malfunction in update_L");
    iout = ip;
    rowim = lr(ip);
    prim = p(rowim);
    if (prim > 0) qrim = q(rowim);
  } else {
    if (ip > nu_ || p(pp) > 0) fatal(ctx, "malfunction in update_L");
    lr(ip) = lr(nu_);
    li(lr(ip)) = static_cast<int>(ip);
    // check for growth in sn
    iout = ilast;
    long i = nu_ + 1;
    if (i > ilast) goto L13;
  L11:
    for (long j = i; j <= mao(i); ++j) {
      if (std::abs(sn(j)) > kGrowth) {
        iout = i - 1;
        goto L13;
      }
    }
    i = mao(i) + 1;
    if (i <= ilast) goto L11;
  L13:
    long j;
    for (j = nu_ + 1; j <= iout; ++j) {
      if (std::abs(sn(j)) > ctx.tol) goto L14;
    }
    j = iout + 1;
  L14:
    rowim = pp;
    prim = iout - j + 1;
    if (prim > 0) {
      long qr_;
      newslot(ctx, pp, prim, ctx.lastr, ctx.irow, p, q, r, s, ws, mxws, qr_,
              ifail);
      if (ifail > 0) return;
      p(pp) = static_cast<int>(prim);
      qrim = q(pp);
      long ii = qrim;
      for (long jj = j; jj <= iout; ++jj) {
        ii = ii + 1;
        ws(ii) = sn(jj);
      }
    }
    for (long ii = nu_; ii <= iout - 1; ++ii) {
      lr(ii) = lr(ii + 1);
      li(lr(ii)) = static_cast<int>(ii);
      lc(ii) = lc(ii + 1);
      li(lc(ii)) = static_cast<int>(ii);
      d(ii) = d(ii + 1);
    }
    lr(iout) = static_cast<int>(pp);
    li(pp) = static_cast<int>(iout);
    nu_ = nu_ - 1;
  }
  // column flma operations to restore L to triangular form
  {
    long iswap = 0;
    for (long i = iout + 1; i <= ilast; ++i) {
      long im = i - 1;
      lc(im) = lc(i);
      li(lc(im)) = static_cast<int>(im);
      long rowi = lr(i);
      long pri = p(rowi);
      bqpd_real u22 = d(i);
      bqpd_real u12;
      if (prim > 0) {
        u12 = A.aiscpri2(rowim, lc(i) - n, at(ws, qrim + 1), bqpd_real(1),
                         im - 1, prim, li);
        if (std::abs(u12) <= ctx.tol) u12 = bqpd_real(0);
      } else {
        u12 = A.aij(rowim, lc(i) - n);
      }
      long qri = 0;
      if (pri > 0) {
        qri = q(rowi);
        long ii = pri - iswap;
        if (ii <= 0) {
          l21 = 0.0;
        } else {
          l21 = ws(qri + ii);
          if (std::abs(l21) <= ctx.tol) l21 = 0.0;
          if (ii == 1) {
            trim(ctx, rowi, pri, qri, q, ws);
            if (pri == 0) erase(rowi, ctx.lastr, ctx.irow, r, s);
            long qr_;
            if (s(rowi) == 0)
              qr_ = mxws;
            else
              qr_ = q(s(rowi));
            if (qri + pri >= qr_) {
              rshift(at(ws, qri), pri, 1);
              qri = qri - 1;
              q(rowi) = static_cast<int>(qri);
            }
          } else {
            pri = pri - 1;
            rshift(at(ws, qri + ii), iswap, 1);
          }
          p(rowi) = static_cast<int>(pri);
        }
      } else {
        l21 = 0.0;
      }
      // l21 is accum_t: evaluate del in double before narrowing (Fortran order).
      bqpd_real del = static_cast<bqpd_real>(u22 - l21 * u12);
      bqpd_real test =
          std::abs(u12) * std::max(bqpd_real(1), std::abs(static_cast<bqpd_real>(l21)));
      long is = pri - prim;
      if (is > 0) test = kGrowth * test;
      if (l21 == 0.0 && is < 0) test = kThresh * test;
      if (std::abs(del) <= test) {
        // no-perm operation for column flma
        bqpd_real rr = -u22 / u12;
        l21 = l21 + rr;
        if (std::abs(l21) <= ctx.tol) l21 = 0.0;
        if (is >= 0) {
          if (prim > 0) {
            mysaxpy(rr, at(ws, qrim + 1), at(ws, qri + is + 1), prim);
            if (std::abs(ws(qri + 1)) <= ctx.tol) trim(ctx, rowi, pri, qri, q, ws);
            if (pri == 0) {
              erase(rowi, ctx.lastr, ctx.irow, r, s);
              p(rowi) = 0;
            }
          }
          if (pri > 0 || l21 != 0.0) {
            long len;
            if (pri == 0)
              len = 0;
            else if (s(rowi) == 0)
              len = mxws - qri;
            else
              len = q(s(rowi)) - qri;
            if (len == pri) {
              long qr_;
              newslot(ctx, rowi, pri + 1, ctx.lastr, ctx.irow, p, q, r, s, ws,
                      mxws, qr_, ifail);
              if (ifail > 0) return;
              qrim = q(rowim);
              qri = q(rowi);
              rshift(at(ws, qri + 1), pri, qr_ - qri);
            }
            pri = pri + 1;
            ws(qri + pri) = static_cast<bqpd_real>(l21);
          }
        } else {
          long pr_ = pri;
          pri = prim + 1;
          long qr_;
          newslot(ctx, rowi, pri, ctx.lastr, ctx.irow, p, q, r, s, ws, mxws, qr_,
                  ifail);
          if (ifail > 0) return;
          qrim = q(rowim);
          qri = q(rowi);
          is = -is;
          for (long j = 1; j <= is; ++j) ws(qri + j) = rr * ws(qrim + j);
          saxpyz(rr, at(ws, qrim + is + 1), at(ws, qr_ + 1), at(ws, qri + is + 1),
                 pr_);
          ws(qri + pri) = static_cast<bqpd_real>(l21);
        }
        p(rowi) = static_cast<int>(pri);
        rowim = rowi;
        prim = pri;
        qrim = qri;
        d(im) = u12;
        // perform accumulated cyclic permutation in subsequent rows
        if (iswap > 0) {
          for (long j = i + 1; j <= ilast; ++j) {
            long rowj = lr(j);
            long prj = p(rowj);
            long iss = prj - j + i;
            if (iss > 0) {
              long qrj = q(rowj);
              if (iss > iswap) {
                long ii = iss - iswap;
                bqpd_real l21v = ws(qrj + ii);
                rshift(at(ws, qrj + ii), iswap, 1);
                ws(qrj + iss) = l21v;
                if (std::abs(ws(qrj + 1)) <= ctx.tol)
                  trim(ctx, rowj, prj, qrj, q, ws);
                if (prj == 0) erase(rowj, ctx.lastr, ctx.irow, r, s);
              } else {
                prj = prj + 1;
                long rrj = r(rowj);
                long len;
                if (rrj == 0)
                  len = qrj;
                else
                  len = qrj - q(rrj) - p(rrj);
                if (len > 0) {
                  rshift(at(ws, qrj), iss, 1);
                  ws(qrj + iss) = bqpd_real(0);
                  qrj = qrj - 1;
                  q(rowj) = static_cast<int>(qrj);
                } else {
                  long qr_;
                  newslot(ctx, rowj, prj, ctx.lastr, ctx.irow, p, q, r, s, ws,
                          mxws, qr_, ifail);
                  if (ifail > 0) return;
                  qrj = q(rowj);
                  qrim = q(rowim);
                  rshift(at(ws, qrj + 1), iss, qr_ - qrj);
                  ws(qrj + iss + 1) = bqpd_real(0);
                  rshift(at(ws, qrj + iss + 2), j - i, qr_ - qrj - 1);
                }
              }
              p(rowj) = static_cast<int>(prj);
            }
          }
        }
        iswap = 0;
      } else {
        // perm operation for column flma
        bqpd_real rr = -static_cast<bqpd_real>(l21);
        if (rr != bqpd_real(0)) {
          if (is >= 0) {
            if (prim > 0) {
              mysaxpy(rr, at(ws, qrim + 1), at(ws, qri + is + 1), prim);
              if (std::abs(ws(qri + 1)) <= ctx.tol) trim(ctx, rowi, pri, qri, q, ws);
              if (pri == 0) erase(rowi, ctx.lastr, ctx.irow, r, s);
            }
            is = pri - prim;
          } else {
            long pr_ = pri;
            pri = prim;
            long qr_;
            newslot(ctx, rowi, pri, ctx.lastr, ctx.irow, p, q, r, s, ws, mxws,
                    qr_, ifail);
            if (ifail > 0) return;
            qrim = q(rowim);
            qri = q(rowi);
            is = -is;
            for (long j = 1; j <= is; ++j) ws(qri + j) = rr * ws(qrim + j);
            saxpyz(rr, at(ws, qrim + is + 1), at(ws, qr_ + 1), at(ws, qri + is + 1),
                   pr_);
            is = 0;
          }
        }
        p(rowi) = static_cast<int>(pri);
        if (u12 != bqpd_real(0)) {
          u12 = -u12 / del;
          if (is > 0) {
            long pr_ = prim;
            prim = pri + 1;
            long qr_;
            newslot(ctx, rowim, prim, ctx.lastr, ctx.irow, p, q, r, s, ws, mxws,
                    qr_, ifail);
            if (ifail > 0) return;
            qrim = q(rowim);
            qri = q(rowi);
            for (long j = 1; j <= is; ++j) ws(qrim + j) = u12 * ws(qri + j);
            saxpyz(u12, at(ws, qri + is + 1), at(ws, qr_ + 1),
                   at(ws, qrim + is + 1), pr_);
            ws(qrim + prim) = u12;
            goto L27;
          } else {
            if (pri > 0) {
              is = -is;
              mysaxpy(u12, at(ws, qri + 1), at(ws, qrim + is + 1), pri);
              if (std::abs(ws(qrim + 1)) <= ctx.tol) {
                trim(ctx, rowim, prim, qrim, q, ws);
                if (prim == 0) erase(rowim, ctx.lastr, ctx.irow, r, s);
                p(rowim) = static_cast<int>(prim);
              }
            }
          }
        }
        if (prim > 0 || u12 != bqpd_real(0)) {
          long len;
          if (prim == 0)
            len = 0;
          else if (s(rowim) == 0)
            len = mxws - qrim;
          else
            len = q(s(rowim)) - qrim;
          if (len == prim) {
            long qr_;
            newslot(ctx, rowim, prim + 1, ctx.lastr, ctx.irow, p, q, r, s, ws,
                    mxws, qr_, ifail);
            if (ifail > 0) return;
            qrim = q(rowim);
            qri = q(rowi);
            rshift(at(ws, qrim + 1), prim, qr_ - qrim);
          }
          prim = prim + 1;
          ws(qrim + prim) = u12;
        }
      L27:
        p(rowim) = static_cast<int>(prim);
        p(rowi) = static_cast<int>(pri);
        d(im) = del;
        { int a_ = lr(i), b_ = lr(i - 1); iexch(a_, b_); lr(i) = a_; lr(i - 1) = b_; }
        { int a_ = li(lr(i)), b_ = li(lr(i - 1)); iexch(a_, b_);
          li(lr(i)) = a_; li(lr(i - 1)) = b_; }
        iswap = iswap + 1;
      }
    }
    lc(ilast) = static_cast<int>(qqq);
    li(qqq) = static_cast<int>(ilast);
    if (prim > 0) {
      d(ilast) = A.aiscpri2(rowim, qqq - n, at(ws, qrim + 1), bqpd_real(1),
                            ilast - 1, prim, li);
    } else {
      d(ilast) = A.aij(rowim, qqq - n);
    }
    // reset mao
    iout = ilast;
    for (long i = ilast; i >= nu_ + 1; --i) {
      mao(i) = static_cast<int>(ilast);
      iout = std::min(iout, i - p(lr(i)));
      if (iout == i) ilast = i - 1;
    }
  }
L30:
  ctx.m2 = static_cast<int>(nu_);
  ctx.m1 = static_cast<int>(n - nu_);
  ifail = 0;
  (void)nm;
  (void)pp;
}

// helper: downcast the abstract MatrixA to the concrete SparseA the sparse
// factorization requires (its internals read the sparse column structure).
SparseA& as_sparse(SolverContext& ctx, MatrixA& A) {
  auto* sp = dynamic_cast<SparseA*>(&A);
  if (!sp) fatal(ctx, "SparseL requires a SparseA matrix");
  return *sp;
}

} // namespace

// ===========================================================================
//  Public interface (sparseL.f:76-504)
// ===========================================================================

// subroutine start_up(n,nm,nmi,a,la,nk,e,ls,aa,ll,mode,ifail)
void SparseL::start_up(SolverContext& ctx, MatrixA& A_, long n, long nm,
                       long nmi, long& nk, RView e, IView ls, RView aa, IView ll,
                       int& mode, int& ifail) {
  SparseA& A = as_sparse(ctx, A_);
  ctx.nfreq = std::min(30, ctx.nfreq);
  // temporary sizing check (ns/nt reused as offsets below)
  ctx.ns = ctx.kk + ctx.kkk + 5 * n;
  ctx.nt = ctx.ll + ctx.lll + 8 * n + nmi;
  ctx.nprof = ctx.mxws - ctx.ns;
  if (ctx.nprof <= 0 || ctx.nt > ctx.mxlws) {
    if (ctx.nout) *ctx.nout << "not enough real (ws) or integer (lws) workspace\n";
    ifail = 7;
    return;
  }
  // set storage map for sparse factors (/sparsec/)
  ctx.ns = n; ctx.ns1 = ctx.ns + 1;
  ctx.nt = ctx.ns + n; ctx.nt1 = ctx.nt + 1;
  ctx.nu = ctx.nt + n; ctx.nu1 = ctx.nu + 1;
  ctx.nx = ctx.nu + n; ctx.nx1 = ctx.nx + 1;
  ctx.np = ctx.nx + n; ctx.np1 = ctx.np + 1;
  ctx.lc = n; ctx.lc1 = ctx.lc + 1;
  ctx.li = ctx.lc + n; ctx.li1 = ctx.li + 1;
  ctx.lm = ctx.li + nmi; ctx.lm1 = ctx.lm + 1;
  ctx.lp = ctx.lm + n; ctx.lp1 = ctx.lp + 1;
  ctx.lq = ctx.lp + n; ctx.lq1 = ctx.lq + 1;
  ctx.lr = ctx.lq + n; ctx.lr1 = ctx.lr + 1;
  ctx.ls_ = ctx.lr + n; ctx.ls1 = ctx.ls_ + 1;
  ctx.lt = ctx.ls_ + n; ctx.lt1 = ctx.lt + 1;
  ctx.mp = -1;
  ctx.mq = -1;

  // convenient aa/ll slices (1-based views whose (1) == aa(off)/ll(off))
  auto AA = [&](long off) { return at(aa, off); };
  auto LL = [&](long off) { return at(ll, off); };

  if (mode >= 3) {
    re_order(ctx, A, n, nm, ll, LL(ctx.lc1), LL(ctx.li1), LL(ctx.lm1),
             LL(ctx.lp1), LL(ctx.lq1), LL(ctx.lr1), LL(ctx.ls1), LL(ctx.lt1),
             AA(ctx.np1), ctx.nprof, ifail);
    if (ifail >= 1) {
      if (ctx.nout) *ctx.nout << "failure in re_order (1)\n";
      if (ifail == 7) return;
      mode = 2;
      goto cold;
    }
    re_factor(ctx, A, n, nm, ll, LL(ctx.lc1), LL(ctx.li1), LL(ctx.lm1),
              LL(ctx.lp1), LL(ctx.lq1), LL(ctx.lr1), LL(ctx.ls1), LL(ctx.lt1),
              AA(ctx.np1), ctx.nprof, aa, ifail);
    if (ifail == 7) return;
    check_L(ctx, n, aa, LL(ctx.lp1), ifail);
    if (ifail == 1) {
      mode = 2;
      goto cold;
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
    return;
  }
cold:
  if (ctx.emin == bqpd_real(0)) {
    ctx.emin = bqpd_real(1);
    for (long i = 1; i <= nmi - n; ++i)
      ctx.emin = std::max(ctx.emin, A.ailen(n, i));
    ctx.emin = bqpd_real(1) / ctx.emin;
  }
  for (long i = 1; i <= n; ++i) {
    ll(i) = static_cast<int>(i);
    ll(ctx.li + i) = static_cast<int>(i);
    e(i) = bqpd_real(1);
  }
  for (long i = n + 1; i <= nmi; ++i) {
    ll(ctx.li + i) = 0;
    e(i) = bqpd_real(0);
  }
  long nu_ = 0;
  if (mode != 0) {
    // shift designated bounds to end and order the resulting rows and columns
    for (long j = 1; j <= nk; ++j) {
      long i = std::abs(ls(j));
      if (i <= n) {
        long nn = n - nu_;
        nu_ = nu_ + 1;
        { int a_ = ls(nu_), b_ = ls(j); iexch(a_, b_); ls(nu_) = a_; ls(j) = b_; }
        long ii = ll(ctx.li + i);
        ll(ii) = ll(nn);
        ll(ctx.li + ll(ii)) = static_cast<int>(ii);
        ll(nn) = static_cast<int>(i);
        ll(ctx.li + i) = static_cast<int>(nn);
      }
    }
    ctx.m2 = static_cast<int>(nu_);  // order/factor read nu via args, not ctx
    order(ctx, A, n, nu_, nk, ll, ls, LL(ctx.li1), LL(ctx.lp1), LL(ctx.lq1),
          LL(ctx.lr1), AA(ctx.np1), ctx.nprof, ifail);
    if (ifail > 0) return;
  }
  factor(ctx, A, n, nmi, nu_, nk, e, ls, AA(ctx.ns1), AA(ctx.nt1), AA(ctx.nu1),
         AA(ctx.nx1), ll, LL(ctx.lc1), LL(ctx.li1), LL(ctx.lm1), LL(ctx.lp1),
         LL(ctx.lq1), LL(ctx.lr1), LL(ctx.ls1), AA(ctx.np1), ctx.nprof, aa,
         ifail);
}

// subroutine refactor(n,nm,a,la,aa,ll,ifail)
void SparseL::refactor(SolverContext& ctx, MatrixA& A_, long n, long nm,
                       RView aa, IView ll, int& ifail) {
  SparseA& A = as_sparse(ctx, A_);
  auto AA = [&](long off) { return at(aa, off); };
  auto LL = [&](long off) { return at(ll, off); };
  re_order(ctx, A, n, nm, ll, LL(ctx.lc1), LL(ctx.li1), LL(ctx.lm1),
           LL(ctx.lp1), LL(ctx.lq1), LL(ctx.lr1), LL(ctx.ls1), LL(ctx.lt1),
           AA(ctx.np1), ctx.nprof, ifail);
  if (ifail >= 1) {
    if (ctx.nout) *ctx.nout << "failure in re_order (2)\n";
    return;
  }
  re_factor(ctx, A, n, nm, ll, LL(ctx.lc1), LL(ctx.li1), LL(ctx.lm1),
            LL(ctx.lp1), LL(ctx.lq1), LL(ctx.lr1), LL(ctx.ls1), LL(ctx.lt1),
            AA(ctx.np1), ctx.nprof, aa, ifail);
  if (ifail == 7) return;
  check_L(ctx, n, aa, LL(ctx.lp1), ifail);
}

// subroutine pivot(p,q,n,nm,a,la,e,aa,ll,ifail,info)
void SparseL::pivot(SolverContext& ctx, MatrixA& A_, long p, long q, long n,
                    long nm, RView e, RView aa, IView ll, int& ifail,
                    IView info) {
  SparseA& A = as_sparse(ctx, A_);
  auto AA = [&](long off) { return at(aa, off); };
  auto LL = [&](long off) { return at(ll, off); };
  if (p != ctx.mp) {
    eptsol(ctx, A, n, p, aa, AA(ctx.ns1), AA(ctx.nt1), aa, AA(ctx.np1), ll,
           LL(ctx.lc1), LL(ctx.li1), LL(ctx.lp1), LL(ctx.lq1));
    if (p > n)
      e(p) = xlen(bqpd_real(0), AA(ctx.ns1 + ctx.m2), ctx.m1);
    else
      e(p) = xlen(bqpd_real(1), AA(ctx.ns1 + ctx.m2), ctx.m1);
    ctx.mp = static_cast<int>(p);
  }
  if (q != ctx.mq) {
    aqsol(ctx, A, n, q, aa, AA(ctx.nt1), AA(ctx.nx1), aa, AA(ctx.np1), ll,
          LL(ctx.lc1), LL(ctx.li1), LL(ctx.lp1), LL(ctx.lq1));
    ctx.mq = static_cast<int>(q);
  }
  // update steepest edge coefficients
  bqpd_real tp = aa(ctx.nt + ll(ctx.li + p));
  if (tp == bqpd_real(0)) tp = ctx.eps;
  bqpd_real ep = e(p);
  bqpd_real eq = bqpd_real(2) / ep;
  for (long i = 1; i <= n; ++i) aa(ctx.nu + i) = eq * aa(ctx.ns + i);
  aqsol(ctx, A, n, -1, aa, AA(ctx.nu1), AA(ctx.nx1), aa, AA(ctx.np1), ll,
        LL(ctx.lc1), LL(ctx.li1), LL(ctx.lp1), LL(ctx.lq1));
  e(p) = bqpd_real(0);
  eq = ep / tp;
  for (long i = 1; i <= nm; ++i) {
    if (e(i) > bqpd_real(0)) {
      long j = ll(ctx.li + i);
      bqpd_real ei = e(i);
      bqpd_real wi = aa(ctx.nt + j) * eq;
      bqpd_real awi = std::abs(wi);
      if (ei >= awi) {
        wi = wi / ei;
        e(i) = std::max(ctx.emin,
                        ei * std::sqrt(std::max(bqpd_real(0),
                                                bqpd_real(1) +
                                                    wi * (wi - aa(ctx.nu + j) / ei))));
      } else {
        wi = ei / wi;
        e(i) = std::max(ctx.emin,
                        awi * std::sqrt(std::max(bqpd_real(0),
                                                 bqpd_real(1) +
                                                     wi * (wi - aa(ctx.nu + j) / ei))));
      }
    }
  }
  e(q) = std::max(ctx.emin, std::abs(eq));
  info(1) = info(1) + 1;
  if (ctx.nup >= ctx.nfreq) {
    // refactorize L
    long ip = ll(ctx.li + p);
    if (p > n) {
      ctx.m2 = ctx.m2 + 1;
      long qq = ll(ctx.lc + ctx.m2);
      ll(ctx.lc + ip) = static_cast<int>(qq);
      ll(ctx.li + qq) = static_cast<int>(ip);
      ll(ctx.li + p) = 0;
    } else {
      ll(ip) = ll(ctx.m2);
      ll(ctx.li + ll(ip)) = static_cast<int>(ip);
      ll(ctx.m2) = static_cast<int>(p);
      ll(ctx.li + p) = ctx.m2;
    }
    if (q > n) {
      ll(ctx.lc + ctx.m2) = static_cast<int>(q);
      ll(ctx.li + q) = ctx.m2;
      ctx.m2 = ctx.m2 - 1;
    } else {
      long iq = ll(ctx.li + q);
      ll(iq) = ll(ctx.m2);
      ll(ctx.li + ll(iq)) = static_cast<int>(iq);
      ll(ctx.m2) = static_cast<int>(q);
      ll(ctx.li + q) = ctx.m2;
    }
    ctx.m1 = static_cast<int>(n - ctx.m2);
    re_order(ctx, A, n, nm, ll, LL(ctx.lc1), LL(ctx.li1), LL(ctx.lm1),
             LL(ctx.lp1), LL(ctx.lq1), LL(ctx.lr1), LL(ctx.ls1), LL(ctx.lt1),
             AA(ctx.np1), ctx.nprof, ifail);
    if (ifail >= 1) {
      if (ctx.nout) *ctx.nout << "failure in re_order (3)\n";
      return;
    }
    re_factor(ctx, A, n, nm, ll, LL(ctx.lc1), LL(ctx.li1), LL(ctx.lm1),
              LL(ctx.lp1), LL(ctx.lq1), LL(ctx.lr1), LL(ctx.ls1), LL(ctx.lt1),
              AA(ctx.np1), ctx.nprof, aa, ifail);
  } else {
    // update L
    update_L(ctx, A, p, q, n, nm, ll, LL(ctx.lc1), LL(ctx.li1), LL(ctx.lm1),
             LL(ctx.lp1), LL(ctx.lq1), LL(ctx.lr1), LL(ctx.ls1), AA(ctx.np1),
             ctx.nprof, aa, AA(ctx.ns1), ifail);
  }
  if (ifail == 7) return;
  ctx.mp = -1;
  ctx.mq = -1;
  check_L(ctx, n, aa, LL(ctx.lp1), ifail);
}

// subroutine fbsub(n,jmin,jmax,a,la,q,b,x,ls,aa,ll,save)
void SparseL::fbsub(SolverContext& ctx, MatrixA& A_, long n, long jmin,
                    long jmax, long q, RView b, RView x, IView ls, RView aa,
                    IView ll, bool save) {
  SparseA& A = as_sparse(ctx, A_);
  auto AA = [&](long off) { return at(aa, off); };
  auto LL = [&](long off) { return at(ll, off); };
  if (save) {
    if (q != ctx.mq) {
      aqsol(ctx, A, n, q, b, AA(ctx.nt1), AA(ctx.nx1), aa, AA(ctx.np1), ll,
            LL(ctx.lc1), LL(ctx.li1), LL(ctx.lp1), LL(ctx.lq1));
      ctx.mq = static_cast<int>(q);
    }
    for (long j = jmin; j <= jmax; ++j) {
      long i = std::abs(ls(j));
      x(i) = aa(ctx.nt + ll(ctx.li + i));
    }
  } else {
    aqsol(ctx, A, n, q, b, AA(ctx.nu1), AA(ctx.nx1), aa, AA(ctx.np1), ll,
          LL(ctx.lc1), LL(ctx.li1), LL(ctx.lp1), LL(ctx.lq1));
    for (long j = jmin; j <= jmax; ++j) {
      long i = std::abs(ls(j));
      x(i) = aa(ctx.nu + ll(ctx.li + i));
    }
  }
}

// subroutine tfbsub(n,a,la,p,b,x,aa,ll,ep,save)
void SparseL::tfbsub(SolverContext& ctx, MatrixA& A_, long n, long p, RView b,
                     RView x, RView aa, IView ll, bqpd_real& ep, bool save) {
  SparseA& A = as_sparse(ctx, A_);
  auto AA = [&](long off) { return at(aa, off); };
  auto LL = [&](long off) { return at(ll, off); };
  if (save) {
    if (p != ctx.mp) {
      eptsol(ctx, A, n, p, b, AA(ctx.ns1), AA(ctx.nt1), aa, AA(ctx.np1), ll,
             LL(ctx.lc1), LL(ctx.li1), LL(ctx.lp1), LL(ctx.lq1));
      ctx.mp = static_cast<int>(p);
    }
    for (long i = 1; i <= n; ++i) x(ll(i)) = aa(ctx.ns + i);
    if (p > n)
      ep = xlen(bqpd_real(0), AA(ctx.ns1 + ctx.m2), ctx.m1);
    else if (p > 0)
      ep = xlen(bqpd_real(1), AA(ctx.ns1 + ctx.m2), ctx.m1);
  } else {
    eptsol(ctx, A, n, p, b, AA(ctx.nu1), AA(ctx.nt1), aa, AA(ctx.np1), ll,
           LL(ctx.lc1), LL(ctx.li1), LL(ctx.lp1), LL(ctx.lq1));
    for (long i = 1; i <= n; ++i) x(ll(i)) = aa(ctx.nu + i);
  }
}

// subroutine newg
void SparseL::newg(SolverContext& ctx) { ctx.mq = -1; }

} // namespace bqpd

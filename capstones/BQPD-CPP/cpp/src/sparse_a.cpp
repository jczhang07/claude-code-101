// BQPD-CPP: thread-safe C++ port of BQPD.
// Original: Copyright, University of Dundee (R. Fletcher), June 1996.
// This file is an AI-assisted translation / derivative work. See ../../NOTICE.
//
// sparse_a.cpp — port of sparseA.f (sparse A representation). Pure: no COMMON.
// Compressed-column format: column i occupies a(la(jp)..la(jp+1)-1) where
// jp = la(0)+i, and la(j) is the row index of the nonzero a(j). la is 0-based.

#include "bqpd/matrix_a.hpp"

#include <cmath>

namespace bqpd {

// subroutine saipy(s,a,la,i,y,n): y += s * column i of A
void SparseA::saipy(bqpd_real s, long i, RView y, long /*n*/) {
  if (s == bqpd_real(0)) return;
  long jp = la0_(0) + i;
  for (long j = la0_(jp); j <= la0_(jp + 1) - 1; ++j) {
    long ir = la0_(j);
    y(ir) = y(ir) + s * a_(j);
  }
}

// subroutine isaipy(s,a,la,i,y,n,lr,li): indirectly addressed saxpy
void SparseA::isaipy(bqpd_real s, long i, RView y, long /*n*/, IView /*lr*/,
                     IView li) {
  if (s == bqpd_real(0)) return;
  long jp = la0_(0) + i;
  for (long j = la0_(jp); j <= la0_(jp + 1) - 1; ++j) {
    long ir = li(la0_(j));
    y(ir) = y(ir) + s * a_(j);
  }
}

// subroutine isaipy1(...,m1): as isaipy but restricted to rows with li<=m1
void SparseA::isaipy1(bqpd_real s, long i, RView y, long /*n*/, IView /*lr*/,
                      IView li, long m1) {
  if (s == bqpd_real(0)) return;
  long jp = la0_(0) + i;
  for (long j = la0_(jp); j <= la0_(jp + 1) - 1; ++j) {
    long ir = li(la0_(j));
    if (ir <= m1) y(ir) = y(ir) + s * a_(j);
  }
}

// function aiscpr(n,a,la,i,x,b): b + column i . x
bqpd_real SparseA::aiscpr(long /*n*/, long i, RView x, bqpd_real b) {
  bqpd_real r = b;
  long jp = la0_(0) + i;
  for (long j = la0_(jp); j <= la0_(jp + 1) - 1; ++j) {
    long ir = la0_(j);
    r = r + x(ir) * a_(j);
  }
  return r;
}

// function daiscpr: double-accumulated aiscpr
accum_t SparseA::daiscpr(long /*n*/, long i, RView x, accum_t b) {
  accum_t r = b;
  long jp = la0_(0) + i;
  for (long j = la0_(jp); j <= la0_(jp + 1) - 1; ++j) {
    long ir = la0_(j);
    r = r + dble(x(ir)) * dble(a_(j));
  }
  return r;
}

// function aiscpri(...,lr,li): indirectly addressed scalar product
bqpd_real SparseA::aiscpri(long /*n*/, long i, RView x, bqpd_real b,
                           IView /*lr*/, IView li) {
  bqpd_real r = b;
  long jp = la0_(0) + i;
  for (long j = la0_(jp); j <= la0_(jp + 1) - 1; ++j) {
    long ir = li(la0_(j));
    r = r + x(ir) * a_(j);
  }
  return r;
}

// function daiscpri: double-accumulated aiscpri
accum_t SparseA::daiscpri(long /*n*/, long i, RView x, accum_t b, IView /*lr*/,
                          IView li) {
  accum_t r = b;
  long jp = la0_(0) + i;
  for (long j = la0_(jp); j <= la0_(jp + 1) - 1; ++j) {
    long ir = li(la0_(j));
    r = r + dble(x(ir)) * dble(a_(j));
  }
  return r;
}

// function aiscpri1(...,m1): indirect scalar product restricted to rows li<=m1
bqpd_real SparseA::aiscpri1(long /*n*/, long i, RView x, bqpd_real b,
                            IView /*lr*/, IView li, long m1) {
  bqpd_real r = b;
  long jp = la0_(0) + i;
  for (long j = la0_(jp); j <= la0_(jp + 1) - 1; ++j) {
    long ir = li(la0_(j));
    if (ir <= m1) r = r + x(ir) * a_(j);
  }
  return r;
}

// function ailen(n,a,la,i): L2 length of column i
bqpd_real SparseA::ailen(long /*n*/, long i) {
  bqpd_real len = bqpd_real(0);
  long jp = la0_(0) + i;
  for (long j = la0_(jp); j <= la0_(jp + 1) - 1; ++j) len = len + a_(j) * a_(j);
  return std::sqrt(len);
}

// subroutine iscatter(a,la,i,li,an,n): scatter column i into an via li
void SparseA::iscatter(long i, IView li, RView an, long /*n*/) {
  long jp = la0_(0) + i;
  for (long j = la0_(jp); j <= la0_(jp + 1) - 1; ++j) an(li(la0_(j))) = a_(j);
}

// subroutine iunscatter(a,la,i,li,an,n): undo iscatter (real op in sparse)
void SparseA::iunscatter(long i, IView li, RView an, long /*n*/) {
  long jp = la0_(0) + i;
  for (long j = la0_(jp); j <= la0_(jp + 1) - 1; ++j)
    an(li(la0_(j))) = bqpd_real(0);
}

// function aij(i,j,a,la): element A(i,j)
bqpd_real SparseA::aij(long i, long j) {
  long jp = la0_(0) + j;
  for (long jj = la0_(jp); jj <= la0_(jp + 1) - 1; ++jj) {
    long ir = la0_(jj);
    if (ir == i) return a_(jj);
  }
  return bqpd_real(0);
}

// function aiscpri2(n,a,la,rowi,coli,ws,di,im,pri,li)  (sparseL.f:1668)
// A sparse-private block scalar product used by SparseL's factor/update code.
bqpd_real SparseA::aiscpri2(long rowi, long coli, RView ws, bqpd_real di,
                            long im, long pri, IView li) const {
  bqpd_real r = bqpd_real(0);
  long jp = la0_(0) + coli;
  for (long j = la0_(jp); j <= la0_(jp + 1) - 1; ++j) {
    long rowj = la0_(j);
    if (rowj == rowi) {
      r = r + di * a_(j);
    } else {
      long ir = li(rowj) - im;
      if (ir > 0) continue;  // label 1: skip
      ir = ir + pri;
      if (ir > 0) r = r + ws(ir) * a_(j);
    }
  }
  return r;
}

// subroutine cscale(n,m,a,la,x,bl,bu,s,menu,ifail)
void SparseA::cscale(long n, long m, RView x, RView bl, RView bu, RView s,
                     int menu, int& ifail) {
  ifail = 2;
  if (menu < 1 || menu > 2) return;
  long pjp = la0_(0);
  if (menu == 1) {
    for (long j = 1; j <= n; ++j) s(j) = bqpd_real(1);
  } else {
    ifail = 1;
    for (long j = 1; j <= n; ++j)
      if (s(j) <= bqpd_real(0)) return;
    for (long j = 1; j <= n; ++j) {
      if (s(j) != bqpd_real(1)) {
        x(j) = x(j) / s(j);
        bl(j) = bl(j) / s(j);
        bu(j) = bu(j) / s(j);
      }
    }
    for (long j = 1; j <= la0_(pjp + 1) - 1; ++j) a_(j) = a_(j) * s(la0_(j));
  }
  for (long i = 1; i <= m; ++i) {
    bqpd_real t = bqpd_real(0);
    for (long j = la0_(pjp + i); j <= la0_(pjp + i + 1) - 1; ++j) {
      a_(j) = s(la0_(j)) * a_(j);
      t = t + a_(j) * a_(j);
    }
    t = std::sqrt(t);
    if (t == bqpd_real(0)) {
      s(n + i) = bqpd_real(1);
    } else {
      s(n + i) = t;
      for (long j = la0_(pjp + i); j <= la0_(pjp + i + 1) - 1; ++j)
        a_(j) = a_(j) / t;
      bl(n + i) = bl(n + i) / t;
      bu(n + i) = bu(n + i) / t;
    }
  }
  ifail = 0;
}

} // namespace bqpd

// BQPD-CPP: thread-safe C++ port of BQPD.
// Original: Copyright, University of Dundee (R. Fletcher), June 1996.
// This file is an AI-assisted translation / derivative work. See ../../NOTICE.
//
// dense_a.cpp — port of denseA.f (dense A representation). Pure: no COMMON.
// The private helpers isaxpy / dscpr / scpri / dscpri from denseA.f become
// file-local functions. Column i of A is a_.col(i) (Fortran a(1,i)).

#include "bqpd/matrix_a.hpp"
#include "bqpd/util.hpp"

#include <cmath>

namespace bqpd {
namespace {

// subroutine isaxpy(a,x,lr,y,n):  y(i) += a * x(lr(i))
void isaxpy(bqpd_real a, RView x, IView lr, RView y, long n) {
  if (a == bqpd_real(0)) return;
  for (long i = 1; i <= n; ++i) y(i) = y(i) + a * x(lr(i));
}

// function dscpr(a,x,y,n):  double-accumulated  a + sum x(i)*y(i)
accum_t dscpr(accum_t a, RView x, RView y, long n) {
  accum_t s = a;
  for (long i = 1; i <= n; ++i) s += dble(x(i)) * dble(y(i));
  return s;
}

// function scpri(a,x,lr,y,n):  a + sum x(lr(i))*y(i)
bqpd_real scpri(bqpd_real a, RView x, IView lr, RView y, long n) {
  bqpd_real s = a;
  for (long i = 1; i <= n; ++i) s += x(lr(i)) * y(i);
  return s;
}

// function dscpri(a,x,lr,y,n):  double-accumulated scpri
accum_t dscpri(accum_t a, RView x, IView lr, RView y, long n) {
  accum_t s = a;
  for (long i = 1; i <= n; ++i) s += dble(x(lr(i))) * dble(y(i));
  return s;
}

} // namespace

void DenseA::saipy(bqpd_real s, long i, RView y, long n) {
  mysaxpy(s, a_.col(i), y, n);
}

void DenseA::isaipy(bqpd_real s, long i, RView y, long n, IView lr, IView /*li*/) {
  isaxpy(s, a_.col(i), lr, y, n);
}

void DenseA::isaipy1(bqpd_real s, long i, RView y, long /*n*/, IView lr,
                     IView /*li*/, long m1) {
  isaxpy(s, a_.col(i), lr, y, m1);
}

bqpd_real DenseA::aiscpr(long n, long i, RView x, bqpd_real b) {
  return scpr(b, a_.col(i), x, n);
}

accum_t DenseA::daiscpr(long n, long i, RView x, accum_t b) {
  return dscpr(b, a_.col(i), x, n);
}

bqpd_real DenseA::aiscpri(long n, long i, RView x, bqpd_real b, IView lr,
                          IView /*li*/) {
  return scpri(b, a_.col(i), lr, x, n);
}

accum_t DenseA::daiscpri(long n, long i, RView x, accum_t b, IView lr,
                         IView /*li*/) {
  return dscpri(b, a_.col(i), lr, x, n);
}

bqpd_real DenseA::aiscpri1(long /*n*/, long i, RView x, bqpd_real b, IView lr,
                           IView /*li*/, long m1) {
  return scpri(b, a_.col(i), lr, x, m1);
}

bqpd_real DenseA::ailen(long n, long i) {
  bqpd_real v = scpr(bqpd_real(0), a_.col(i), a_.col(i), n);
  return std::sqrt(v);
}

void DenseA::iscatter(long i, IView li, RView an, long n) {
  // an(li(j)) = a(j,i)
  for (long j = 1; j <= n; ++j) an(li(j)) = a_(j, i);
}

void DenseA::iunscatter(long /*i*/, IView /*li*/, RView /*an*/, long /*n*/) {
  // no-op in dense (present for interface compatibility with sparseA)
}

bqpd_real DenseA::aij(long i, long j) { return a_(i, j); }

// subroutine cscale(n,m,a,la,x,bl,bu,s,menu,ifail)
void DenseA::cscale(long n, long m, RView x, RView bl, RView bu, RView s,
                    int menu, int& ifail) {
  ifail = 2;
  if (menu < 1 || menu > 2) return;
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
        a_(j, 0) = a_(j, 0) * s(j);
      }
    }
  }
  for (long i = 1; i <= m; ++i) {
    bqpd_real t = bqpd_real(0);
    for (long j = 1; j <= n; ++j) {
      a_(j, i) = a_(j, i) * s(j);
      t = t + a_(j, i) * a_(j, i);
    }
    t = std::sqrt(t);
    if (t == bqpd_real(0)) {
      s(n + i) = bqpd_real(1);
    } else {
      s(n + i) = t;
      for (long j = 1; j <= n; ++j) a_(j, i) = a_(j, i) / t;
      bl(n + i) = bl(n + i) / t;
      bu(n + i) = bu(n + i) / t;
    }
  }
  ifail = 0;
}

} // namespace bqpd

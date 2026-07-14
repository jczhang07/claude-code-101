// BQPD-CPP: thread-safe C++ port of BQPD.
// Original: Copyright, University of Dundee (R. Fletcher), June 1996.
// This file is an AI-assisted translation / derivative work. See ../../NOTICE.
//
// util.cpp — port of util.f (dense matrix utilities). Ported line-for-line;
// Fortran 1-based indexing is preserved via View1<> and the (v + off) slice.

#include "bqpd/util.hpp"

#include <cmath>

namespace bqpd {

// function scpr(a,x,y,n)
bqpd_real scpr(bqpd_real a, RView x, RView y, long n) {
  bqpd_real s = a;
  for (long i = 1; i <= n; ++i) s += x(i) * y(i);
  return s;
}

// subroutine rsol(n,nn,nmax,R,b)
void rsol(long n, long nn, long nmax, RView R, RView b) {
  long n1 = nmax + 1;
  long ii = nn;
  b(n) = b(n) / R(nn);
  for (long i = n - 1; i >= 1; --i) {
    ii = ii - n1 + i;
    // b(i)=-scpr(-b(i),R(ii+1),b(i+1),n-i)/R(ii)
    b(i) = -scpr(-b(i), R + ii, b + i, n - i) / R(ii);
  }
}

// subroutine rtsol(n,nn,nmax,R,b)   (nn set on exit)
void rtsol(long n, long& nn, long nmax, RView R, RView b) {
  long n2 = nmax + 2;
  nn = 1;
  b(1) = b(1) / R(1);
  for (long i = 2; i <= n; ++i) {
    long i1 = i - 1;
    mysaxpy(-b(i1), R + nn, b + i1, n - i1);  // R(nn+1), b(i)
    nn = nn + n2 - i;
    b(i) = b(i) / R(nn);
  }
}

// subroutine brots(n,nmax,k,kk,R,v)
void brots(long n, long nmax, long k, long kk, RView R, RView v) {
  long ipip = kk;
  for (long i = k - 1; i >= 1; --i) {
    long ip = i + 1;
    long ipi = ipip - nmax + i;
    long ii = ipi - 1;
    bqpd_real cs, sn;
    angle(v(i), v(ip), cs, sn);
    rot(n - i, R + (ipi - 1), R + (ipip - 1), cs, sn);  // R(ipi), R(ipip)
    v(ip) = sn * R(ii);
    R(ii) = cs * R(ii);
    ipip = ii;
  }
}

// subroutine frots(nr,nc,nmax,R,v)
void frots(long nr, long nc, long nmax, RView R, RView v) {
  long ii = 1;
  for (long i = 1; i <= nc; ++i) {
    long ip = i + 1;
    long ipi = ii + 1;
    long ipip = ipi + nmax - i;
    bqpd_real cs, sn;
    angle(R(ii), v(ip), cs, sn);
    rot(nr - i, R + (ipi - 1), R + (ipip - 1), cs, sn);  // R(ipi), R(ipip)
    ii = ipip;
  }
}

// subroutine angle(a,b,cos,sin)
void angle(bqpd_real& a, bqpd_real& b, bqpd_real& cs, bqpd_real& sn) {
  bqpd_real z = std::sqrt(a * a + b * b);
  if (z == bqpd_real(0)) {
    cs = bqpd_real(1);
    sn = bqpd_real(0);
    return;
  }
  cs = a / z;
  sn = b / z;
  a = z;
  b = bqpd_real(0);
}

// subroutine rot(n,a,b,cos,sin)
void rot(long n, RView a, RView b, bqpd_real cs, bqpd_real sn) {
  if (sn == bqpd_real(0)) {
    if (cs > bqpd_real(0)) {
      for (long i = 1; i <= n; ++i) b(i) = -b(i);
    } else {
      for (long i = 1; i <= n; ++i) a(i) = -a(i);
    }
  } else if (cs == bqpd_real(0)) {
    if (sn >= bqpd_real(0)) {
      for (long i = 1; i <= n; ++i) {
        bqpd_real z = a(i);
        a(i) = b(i);
        b(i) = z;
      }
    } else {
      for (long i = 1; i <= n; ++i) {
        bqpd_real z = a(i);
        a(i) = -b(i);
        b(i) = -z;
      }
    }
  } else {
    for (long i = 1; i <= n; ++i) {
      bqpd_real z = a(i);
      a(i) = cs * z + sn * b(i);
      b(i) = sn * z - cs * b(i);
    }
  }
}

// subroutine mysaxpy(a,x,y,n)
void mysaxpy(bqpd_real a, RView x, RView y, long n) {
  if (a == bqpd_real(0)) return;
  for (long i = 1; i <= n; ++i) y(i) = y(i) + a * x(i);
}

// subroutine saxpys(a,x,is,y,n)
void saxpys(bqpd_real a, RView x, long is, RView y, long n) {
  if (a == bqpd_real(0)) return;
  long ix = 1;
  for (long i = 1; i <= n; ++i) {
    y(i) = y(i) + a * x(ix);
    ix = ix + is;
  }
}

// subroutine saxpyx(a,x,y,n)
void saxpyx(bqpd_real a, RView x, RView y, long n) {
  if (a == bqpd_real(0)) {
    for (long i = 1; i <= n; ++i) x(i) = y(i);
  } else {
    for (long i = 1; i <= n; ++i) x(i) = y(i) + a * x(i);
  }
}

// subroutine saxpyz(a,x,y,z,n)
void saxpyz(bqpd_real a, RView x, RView y, RView z, long n) {
  if (a == bqpd_real(0)) {
    for (long i = 1; i <= n; ++i) z(i) = y(i);
  } else {
    for (long i = 1; i <= n; ++i) z(i) = y(i) + a * x(i);
  }
}

// subroutine saxpyi(a,x,y,n)
void saxpyi(bqpd_real a, RView x, RView y, long n) {
  if (a == bqpd_real(0)) {
    for (long i = 1; i <= n; ++i) rexch(x(i), y(i));
  } else {
    for (long i = 1; i <= n; ++i) {
      bqpd_real z = y(i);
      y(i) = x(i) + a * y(i);
      x(i) = z;
    }
  }
}

// function xlen(a,x,n)
bqpd_real xlen(bqpd_real a, RView x, long n) {
  bqpd_real xl = a;
  for (long i = 1; i <= n; ++i) xl += x(i) * x(i);
  // overflow test (matches the Fortran `xlen+xlen .le. xlen` guard)
  if (xl + xl <= xl) {
    if (xl > bqpd_real(0)) {
      bqpd_real xmx;
      long i;
      linf(n, x, xmx, i);
      xl = (a / xmx) * (a / xmx);
      for (long k = 1; k <= n; ++k) xl += (x(k) / xmx) * (x(k) / xmx);
      xl = xmx * std::sqrt(xl);
    }
  } else {
    xl = std::sqrt(xl);
  }
  return xl;
}

// subroutine linf(n,x,z,iz)
void linf(long n, RView x, bqpd_real& z, long& iz) {
  z = bqpd_real(0);
  for (long i = 1; i <= n; ++i) {
    bqpd_real a = std::abs(x(i));
    if (a > z) {
      z = a;
      iz = i;
    }
  }
}

// subroutine rshift(r,n,k)
void rshift(RView r, long n, long k) {
  if (k > 0) {
    for (long i = 1; i <= n; ++i) r(i) = r(i + k);
  } else if (k < 0) {
    for (long i = n; i >= 1; --i) r(i) = r(i + k);
  }
}

// subroutine ishift(l,n,k)   (l is an INTEGER array under the (a-h,o-z) rule)
void ishift(IView l, long n, long k) {
  if (k > 0) {
    for (long i = 1; i <= n; ++i) l(i) = l(i + k);
  } else if (k < 0) {
    for (long i = n; i >= 1; --i) l(i) = l(i + k);
  }
}

// subroutine rexch(a,b)
void rexch(bqpd_real& a, bqpd_real& b) {
  bqpd_real z = a;
  a = b;
  b = z;
}

// subroutine vexch(a,b,n)
void vexch(RView a, RView b, long n) {
  for (long i = 1; i <= n; ++i) {
    bqpd_real z = a(i);
    a(i) = b(i);
    b(i) = z;
  }
}

// subroutine iexch(i,j)
void iexch(int& i, int& j) {
  int k = i;
  i = j;
  j = k;
}

} // namespace bqpd

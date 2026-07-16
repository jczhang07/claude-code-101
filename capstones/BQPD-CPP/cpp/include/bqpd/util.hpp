// BQPD-CPP: thread-safe C++ port of BQPD.
// Original: Copyright, University of Dundee (R. Fletcher), June 1996.
// This file is an AI-assisted translation / derivative work. See ../../../NOTICE.
//
// util.hpp — dense matrix utilities (port of util.f).
//
// These routines are pure (the Fortran uses no COMMON here), so they take no
// SolverContext. Arrays are 1-based View1<> to match the Fortran line-for-line.
// `cos`/`sin` Fortran arguments are renamed `cs`/`sn` to avoid shadowing std.

#ifndef BQPD_UTIL_HPP
#define BQPD_UTIL_HPP

#include "bqpd/array_view.hpp"

namespace bqpd {

// scpr = a + sum_{i=1..n} x(i)*y(i)   (accumulates in the working precision)
bqpd_real scpr(bqpd_real a, RView x, RView y, long n);

// solve R x = b, R nxn upper triangular in packed single-suffix form; b <- x.
// nn indexes R(n,n) = n*(3-n)/2+(n-1)*nmax  (input).
void rsol(long n, long nn, long nmax, RView R, RView b);

// solve R^T x = b, same packed convention; nn set on exit (output).
void rtsol(long n, long& nn, long nmax, RView R, RView b);

// backward sweep of Givens rotations applied to R and v.
void brots(long n, long nmax, long k, long kk, RView R, RView v);

// forward sweep of Givens rotations. nr is nc or nc+1.
void frots(long nr, long nc, long nmax, RView R, RView v);

// Givens: z=sqrt(a^2+b^2); cs=a/z, sn=b/z, a<-z, b<-0 (a,b in/out).
void angle(bqpd_real& a, bqpd_real& b, bqpd_real& cs, bqpd_real& sn);

// apply Givens rotation to two length-n vectors a,b.
void rot(long n, RView a, RView b, bqpd_real cs, bqpd_real sn);

void mysaxpy(bqpd_real a, RView x, RView y, long n);          // y <- y + a*x
void saxpys(bqpd_real a, RView x, long is, RView y, long n);  // strided x
void saxpyx(bqpd_real a, RView x, RView y, long n);           // result in x
void saxpyz(bqpd_real a, RView x, RView y, RView z, long n);  // result in z
void saxpyi(bqpd_real a, RView x, RView y, long n);           // interchange x,y

// l2 length of [a:x], a in {0,1}, overflow-protected.
bqpd_real xlen(bqpd_real a, RView x, long n);

// l-infinity norm: z = max|x(i)|, iz = its index.
void linf(long n, RView x, bqpd_real& z, long& iz);

void rshift(RView r, long n, long k);  // real shift r(i)=r(i+k)
void ishift(IView l, long n, long k);  // integer shift l(i)=l(i+k)

void rexch(bqpd_real& a, bqpd_real& b);       // scalar exchange
void vexch(RView a, RView b, long n);          // vector exchange
void iexch(int& i, int& j);                    // integer exchange

} // namespace bqpd

#endif // BQPD_UTIL_HPP

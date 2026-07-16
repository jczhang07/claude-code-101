// BQPD-CPP: thread-safe C++ port of BQPD.
// Original: Copyright, University of Dundee (R. Fletcher), June 1996.
// This file is an AI-assisted translation / derivative work. See ../../../NOTICE.
//
// array_view.hpp — 1-based, non-owning array views.
//
// The Fortran is written with 1-based, column-major, assumed-size arrays
// (`dimension x(*)`), and passes array *slices* by giving a routine a starting
// element (e.g. ws(lu1), lws(ll1), aa(nt1)). To keep the C++ port auditable
// line-for-line against the Fortran, we mirror that model exactly:
//
//   * View1<T>       models `dimension x(*)` — 1-based operator().
//     v(i)           == Fortran x(i)              (i >= 1)
//     v + off        == Fortran x(1+off)          (slice; keeps 1-based origin)
//
//   * AView          models the dense A: `a(la,0:*)` column-major with stride
//     A(i,j)         == Fortran a(i,j)  = p[(i-1) + j*la]   (i>=1, j>=0)
//
// Views carry no length (like Fortran assumed-size). Define BQPD_BOUNDS to get
// a checked build. Owning storage lives in std::vector in the driver/tests;
// views are constructed from .data() at the call boundary.

#ifndef BQPD_ARRAY_VIEW_HPP
#define BQPD_ARRAY_VIEW_HPP

#include "bqpd/config.hpp"

#ifdef BQPD_BOUNDS
#include <cassert>
#include <cstddef>
#endif

namespace bqpd {

// 1-based view over a contiguous buffer (Fortran `dimension x(*)`).
template <class T>
struct View1 {
  T* p = nullptr;
#ifdef BQPD_BOUNDS
  // Optional length for a checked build (0 == unknown / unchecked).
  std::size_t n = 0;
#endif

  View1() = default;
  explicit View1(T* base) : p(base) {}
#ifdef BQPD_BOUNDS
  View1(T* base, std::size_t len) : p(base), n(len) {}
#endif

  // 1-based element access: v(i) == Fortran x(i).
  T& operator()(long i) const {
#ifdef BQPD_BOUNDS
    assert(i >= 1 && "View1: index below 1");
    if (n) assert(static_cast<std::size_t>(i) <= n && "View1: index past end");
#endif
    return p[i - 1];
  }

  // Slice keeping the 1-based origin: (v + off)(i) == v(off + i).
  // Models Fortran passing ws(1+off) as an assumed-size argument.
  View1 operator+(long off) const {
#ifdef BQPD_BOUNDS
    return View1{p + off, n ? (off <= static_cast<long>(n) ? n - off : 0) : 0};
#else
    return View1{p + off};
#endif
  }

  bool is_null() const { return p == nullptr; }
};

using RView = View1<bqpd_real>;  // real workspace / vectors
using IView = View1<int>;        // integer workspace / index vectors

// 0-based view (Fortran `dimension x(0:*)`). Used for the sparse `la(0:*)`
// column-pointer/row-index array. v0(k) == Fortran x(k), k>=0.
template <class T>
struct View0 {
  T* p = nullptr;
  View0() = default;
  explicit View0(T* base) : p(base) {}
  T& operator()(long i) const { return p[i]; }  // 0-based
};

using IView0 = View0<int>;

// Dense A: column-major with column stride `la`, columns numbered from 0.
// Mirrors Fortran `dimension a(la,0:*)`, accessed a(i,j).
struct AView {
  bqpd_real* p = nullptr;
  long la = 0;  // column stride (>= n)

  AView() = default;
  AView(bqpd_real* base, long stride) : p(base), la(stride) {}

  // A(i,j) == Fortran a(i,j), i in [1..], j in [0..].
  bqpd_real& operator()(long i, long j) const { return p[(i - 1) + j * la]; }

  // Start of column j as a 1-based view (Fortran a(1,j)).
  RView col(long j) const { return RView{p + j * la}; }
};

} // namespace bqpd

#endif // BQPD_ARRAY_VIEW_HPP

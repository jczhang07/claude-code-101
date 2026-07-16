// BQPD-CPP: thread-safe C++ port of BQPD.
// Original: Copyright, University of Dundee (R. Fletcher), June 1996.
// This file is an AI-assisted translation / derivative work. See ../../../NOTICE.
//
// config.hpp — precision configuration.
//
// The original Fortran is authored so that single vs double precision is a
// mechanical switch (README / bqpd.tex): change the `implicit ... precision`
// statements and the tolerance defaults. We reproduce that switch here.
//
//  * `bqpd_real`  — the working real type (double by default; float under
//                   -DBQPD_SINGLE). Governs everything the Fortran declares
//                   real via the `implicit` statements.
//  * `accum_t`    — an ALWAYS-double accumulator type. The Fortran keeps a set
//                   of dot-product / factorization accumulators in double even
//                   in a single-precision build (daiscpr, dscpr, daiscpri,
//                   dscpri, l11, l21, thresh, and the rexch/vexch temporaries),
//                   promoting operands with dble(). We map dble() -> accum_t.
//
// When bqpd_real == double the two types coincide, exactly as the Fortran.

#ifndef BQPD_CONFIG_HPP
#define BQPD_CONFIG_HPP

namespace bqpd {

#ifdef BQPD_SINGLE
using bqpd_real = float;
#else
using bqpd_real = double;
#endif

// Always double, regardless of BQPD_SINGLE (matches the Fortran `double
// precision` accumulators that survive the single-precision switch).
using accum_t = double;

// dble() in Fortran -> promotion to the double accumulator type.
constexpr accum_t dble(bqpd_real v) { return static_cast<accum_t>(v); }

} // namespace bqpd

#endif // BQPD_CONFIG_HPP

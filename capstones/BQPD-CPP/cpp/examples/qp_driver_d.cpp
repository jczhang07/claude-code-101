// BQPD-CPP: thread-safe C++ port of BQPD.
// Original: Copyright, University of Dundee (R. Fletcher), June 1996.
// This file is an AI-assisted translation / derivative work. See ../../NOTICE.
//
// qp_driver_d.cpp — dense driver (port of QPdriverd.f). Loads a dense problem
// file (avgas.d format) via DenseProblem, runs one solve, and prints the
// results in the same layout as the Fortran driver so the output can be
// compared against the golden reference.
//
// Usage:  qp_driver_d <problem-basename> [gdiag goffdiag]
//   e.g.  qp_driver_d path/to/avgas 4 -1
// The Hessian defaults to the tridiagonal Toeplitz (diag=4, offdiag=-1) used by
// the avgas example when ng=0.

#include "dense_problem.hpp"

#include <cmath>
#include <cstdio>
#include <iostream>
#include <string>

using namespace bqpd;

int main(int argc, char** argv) {
  if (argc < 2) {
    std::fprintf(stderr, "usage: %s <problem-basename> [gdiag goffdiag]\n",
                 argv[0]);
    return 2;
  }
  std::string base = argv[1];
  bqpd_real gdiag = (argc > 2) ? std::stod(argv[2]) : bqpd_real(4);
  bqpd_real goff = (argc > 3) ? std::stod(argv[3]) : bqpd_real(-1);

  try {
    DenseProblem prob(base, gdiag, goff);
    DenseResult res = prob.solve();
    long n = prob.n();

    std::cout.precision(17);
    std::cout << " Objective = " << res.f << "   k = " << res.k << "\n";
    std::cout << " ifail = " << res.ifail
              << "   Number of pivots = " << res.pivots << "\n";
    if (n > 40) return res.ifail;
    long nkout = n - res.k;
    std::cout << " x =";
    for (long i = 1; i <= n; ++i) std::cout << " " << res.x[i];
    std::cout << "\n active constraints =";
    for (long i = 1; i <= nkout; ++i) std::cout << " " << res.ls[i];
    std::cout << "\n Lagrange multipliers =";
    for (long i = 1; i <= nkout; ++i)
      std::cout << " " << res.r[std::abs(res.ls[i])];
    std::cout << "\n";
    return res.ifail;
  } catch (const std::exception& e) {
    std::fprintf(stderr, "error: %s\n", e.what());
    return 2;
  }
}

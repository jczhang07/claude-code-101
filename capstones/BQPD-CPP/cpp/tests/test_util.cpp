// BQPD-CPP: unit tests for the util.f port.
// AI-assisted derivative work of R. Fletcher's BQPD. See ../../NOTICE.
//
// The riskiest routines are the packed single-suffix triangular solves
// rsol / rtsol; we check them against a reference solve. We also exercise the
// Givens (angle/rot) and saxpy family.

#include "bqpd/util.hpp"

#include <cmath>
#include <cstdio>
#include <vector>

using namespace bqpd;

static int failures = 0;

static void check(bool ok, const char* what) {
  if (!ok) {
    std::printf("FAIL: %s\n", what);
    ++failures;
  }
}

static bool close(double a, double b, double tol = 1e-12) {
  return std::abs(a - b) <= tol * (1.0 + std::abs(b));
}

int main() {
  // ---- rsol / rtsol on a packed 4x4 upper-triangular R, stride nmax=6 -----
  // R = [[2,1,-1,3],[0,3,2,-1],[0,0,4,1],[0,0,0,5]]
  // Packed single-suffix (row i in positions 1:n, stride nmax); see util.f.
  const long n = 4, nmax = 6;
  std::vector<bqpd_real> Rp = {2, 1, -1, 3, 0, 0, 3, 2, -1, 0, 0,
                               4, 1, 0, 0, 5, 0, 0};
  RView R{Rp.data()};

  // nn = n*(3-n)/2 + (n-1)*nmax  (1-based index of R(n,n))
  long nn = n * (3 - n) / 2 + (n - 1) * nmax;
  check(nn == 16, "rsol nn index");
  check(close(R(nn), 5.0), "R(n,n) == 5");

  {
    std::vector<bqpd_real> bv = {1, 2, 3, 4};
    RView b{bv.data()};
    rsol(n, nn, nmax, R, b);
    // reference (numpy solve R x = b)
    check(close(b(1), -0.7083333333333335), "rsol x1");
    check(close(b(2), 0.5666666666666665), "rsol x2");
    check(close(b(3), 0.55), "rsol x3");
    check(close(b(4), 0.8), "rsol x4");
  }
  {
    std::vector<bqpd_real> bv = {1, 2, 3, 4};
    RView b{bv.data()};
    long nn_out = 0;
    rtsol(n, nn_out, nmax, R, b);
    check(nn_out == 16, "rtsol nn on exit");
    // reference (numpy solve R^T x = b)
    check(close(b(1), 0.5), "rtsol x1");
    check(close(b(2), 0.49999999999999994), "rtsol x2");
    check(close(b(3), 0.6249999999999999), "rtsol x3");
    check(close(b(4), 0.475), "rtsol x4");
  }

  // ---- scpr ----------------------------------------------------------------
  {
    std::vector<bqpd_real> xv = {1, 2, 3}, yv = {4, 5, 6};
    check(close(scpr(1.0, RView{xv.data()}, RView{yv.data()}, 3), 1 + 4 + 10 + 18),
          "scpr");
  }

  // ---- angle / rot: rotating (a,b) should zero the second component --------
  {
    bqpd_real a = 3.0, b = 4.0, cs, sn;
    angle(a, b, cs, sn);
    check(close(a, 5.0), "angle: a becomes hypot");
    check(close(b, 0.0), "angle: b zeroed");
    check(close(cs, 0.6) && close(sn, 0.8), "angle: cs,sn");
  }

  // ---- mysaxpy -------------------------------------------------------------
  {
    std::vector<bqpd_real> xv = {1, 1, 1}, yv = {10, 20, 30};
    mysaxpy(2.0, RView{xv.data()}, RView{yv.data()}, 3);
    check(close(yv[0], 12) && close(yv[1], 22) && close(yv[2], 32), "mysaxpy");
  }

  // ---- linf ----------------------------------------------------------------
  {
    std::vector<bqpd_real> xv = {-1, 7, -9, 3};
    bqpd_real z;
    long iz;
    linf(4, RView{xv.data()}, z, iz);
    check(close(z, 9) && iz == 3, "linf");
  }

  // ---- xlen ----------------------------------------------------------------
  {
    std::vector<bqpd_real> xv = {3, 4};
    check(close(xlen(0.0, RView{xv.data()}, 2), 5.0), "xlen");
  }

  // ---- iexch / rexch -------------------------------------------------------
  {
    int i = 3, j = 7;
    iexch(i, j);
    check(i == 7 && j == 3, "iexch");
    bqpd_real a = 1.5, b = 2.5;
    rexch(a, b);
    check(close(a, 2.5) && close(b, 1.5), "rexch");
  }

  if (failures == 0) {
    std::printf("test_util: all passed\n");
    return 0;
  }
  std::printf("test_util: %d failure(s)\n", failures);
  return 1;
}

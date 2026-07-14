// BQPD-CPP: smoke test for the single-precision (float) library variant.
// AI-assisted derivative work of R. Fletcher's BQPD. See ../../NOTICE.
//
// This translation unit is compiled with BQPD_SINGLE and linked against
// libbqpd_single, so bqpd_real == float throughout. Single precision cannot
// reach the double-precision golden to 1e-9, so we only assert the solve
// succeeds and lands near the known optimum (loose float tolerance). Its real
// job is to prove the single-precision library builds, links, and runs.

#include "../examples/dense_problem.hpp"

#include <cmath>
#include <cstdio>

using namespace bqpd;

#ifndef AVGAS_BASE
#define AVGAS_BASE "avgas"
#endif

int main() {
  static_assert(sizeof(bqpd_real) == sizeof(float),
                "test_single must be built with BQPD_SINGLE (float)");

  DenseProblem prob(AVGAS_BASE, bqpd_real(4), bqpd_real(-1));
  DenseResult res = prob.solve();

  int failures = 0;
  if (res.ifail != 0) {
    std::printf("FAIL: ifail = %d\n", res.ifail);
    ++failures;
  }
  // Loose tolerance: single precision, ~1e-4 relative is plenty to confirm it
  // converged to the right optimum.
  if (std::abs(res.f - (-4.4832193648529595)) > 1e-3) {
    std::printf("FAIL: objective %.8g not near -4.48322\n",
                static_cast<double>(res.f));
    ++failures;
  }
  const int expect_ls[5] = {8, 9, 16, 17, 10};
  for (int i = 0; i < 5; ++i)
    if (res.ls[i + 1] != expect_ls[i]) {
      std::printf("FAIL: active constraint %d\n", i);
      ++failures;
    }

  if (failures == 0) {
    std::printf("test_single: OK (float build converged, obj=%.7g)\n",
                static_cast<double>(res.f));
    return 0;
  }
  return 1;
}

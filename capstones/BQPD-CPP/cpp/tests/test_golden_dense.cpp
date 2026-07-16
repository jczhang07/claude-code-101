// BQPD-CPP: golden-output test for the dense solver.
// AI-assisted derivative work of R. Fletcher's BQPD. See ../../NOTICE.
//
// Solves avgas.d once and checks the objective, active set, and multipliers
// against the values produced by the original Fortran (captured in
// reference/golden/avgas.d.expected).

#include "../examples/dense_problem.hpp"

#include <cmath>
#include <cstdio>

using namespace bqpd;

#ifndef AVGAS_BASE
#define AVGAS_BASE "avgas"
#endif

int main() {
  int failures = 0;
  auto check = [&](bool ok, const char* what) {
    if (!ok) {
      std::printf("FAIL: %s\n", what);
      ++failures;
    }
  };
  auto close = [](double a, double b, double tol = 1e-9) {
    return std::abs(a - b) <= tol * (1.0 + std::abs(b));
  };

  DenseProblem prob(AVGAS_BASE, 4.0, -1.0);
  DenseResult res = prob.solve();

  check(res.ifail == 0, "ifail == 0");
  check(res.pivots == 7, "pivots == 7");
  check(res.k == 3, "k == 3");
  check(close(res.f, -4.4832193648529595), "objective");

  // active set [8 9 16 17 10]
  const int expect_ls[5] = {8, 9, 16, 17, 10};
  for (int i = 0; i < 5; ++i)
    check(res.ls[i + 1] == expect_ls[i], "active constraint");

  // solution vector
  const double expect_x[8] = {
      0.15679405965515791, 0.84320594034484209, 0.53140076351889920,
      0.46859923648110080, 0.54392331249737802, 0.12486890128791373,
      0.74640265134035322, 0.0};
  for (int i = 0; i < 8; ++i) check(close(res.x[i + 1], expect_x[i]), "x[i]");

  // Lagrange multipliers r(abs(ls(i))) for i=1..5
  const double expect_mult[5] = {2.2383479464697746, 0.91232118135671447,
                                 0.13925829592650082, 1.5969501195620255,
                                 0.60397701052984853};
  for (int i = 0; i < 5; ++i)
    check(close(res.r[std::abs(res.ls[i + 1])], expect_mult[i]), "multiplier");

  if (failures == 0) {
    std::printf("test_golden_dense: all passed\n");
    return 0;
  }
  std::printf("test_golden_dense: %d failure(s)\n", failures);
  return 1;
}

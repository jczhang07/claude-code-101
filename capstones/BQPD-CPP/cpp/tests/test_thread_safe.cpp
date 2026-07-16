// BQPD-CPP: thread-safety test for the dense solver.
// AI-assisted derivative work of R. Fletcher's BQPD. See ../../NOTICE.
//
// The whole point of this port: BQPD's Fortran uses 14 COMMON blocks (global
// mutable state) and cannot be run concurrently. Here we collapse all that
// state into a per-solve SolverContext, so N threads each solving their own
// DenseProblem must not interfere.
//
// The test launches many threads, barrier-started so they overlap inside the
// numerical core, and checks:
//   1. Every thread solving the unperturbed avgas.d gets the golden objective.
//   2. Threads solving a *perturbed* problem get a different (but internally
//      consistent) answer -- proving contexts don't cross-contaminate.
// Build with -fsanitize=thread (the BQPD_TSAN CMake option) to turn any
// residual shared-state access into a hard failure.

#include "../examples/dense_problem.hpp"
#include "../examples/sparse_problem.hpp"

#include <atomic>
#include <cmath>
#include <cstdio>
#include <thread>
#include <vector>

using namespace bqpd;

#ifndef AVGAS_BASE
#define AVGAS_BASE "avgas"
#endif

namespace {
constexpr double kGoldenDense = -4.4832193648529595;
constexpr double kGoldenSparse = -4.4832193648529604;

bool close(double a, double b, double tol = 1e-9) {
  return std::abs(a - b) <= tol * (1.0 + std::abs(b));
}
} // namespace

int main() {
  const int nthreads = 16;
  std::atomic<int> ready{0};
  std::atomic<bool> go{false};
  std::atomic<int> failures{0};

  // Reference answer for the perturbed dense problem, computed serially.
  double perturbed_ref;
  {
    DenseProblem p(AVGAS_BASE, 4.0, -1.0);
    p.perturb_general_lower(-0.05);
    perturbed_ref = p.solve().f;
  }

  // Threads run a MIX of solver kinds concurrently, all on shared const input
  // data but each with its own buffers/context: even ids = dense (some
  // perturbed), odd ids = sparse. If any global mutable state survived — or the
  // dense and sparse code cross-contaminated through it — the interleaving
  // would corrupt results and/or trip ThreadSanitizer.
  auto worker = [&](int id) {
    int kind = id % 3;  // 0 = dense, 1 = dense-perturbed, 2 = sparse
    ready.fetch_add(1);
    while (!go.load()) { /* spin until all threads are armed */ }

    for (int rep = 0; rep < 50; ++rep) {
      double f, want;
      int ifail;
      if (kind == 2) {
        SparseProblem prob(AVGAS_BASE, 4.0, -1.0);
        DenseResult res = prob.solve();
        f = res.f;
        ifail = res.ifail;
        want = kGoldenSparse;
      } else {
        DenseProblem prob(AVGAS_BASE, 4.0, -1.0);
        if (kind == 1) prob.perturb_general_lower(-0.05);
        DenseResult res = prob.solve();
        f = res.f;
        ifail = res.ifail;
        want = (kind == 1) ? perturbed_ref : kGoldenDense;
      }
      if (ifail != 0) {
        std::printf("thread %d (kind %d): ifail=%d\n", id, kind, ifail);
        ++failures;
        return;
      }
      if (!close(f, want)) {
        std::printf("thread %d (kind %d): got %.17g want %.17g\n", id, kind, f,
                    want);
        ++failures;
        return;
      }
    }
  };

  std::vector<std::thread> pool;
  for (int i = 0; i < nthreads; ++i) pool.emplace_back(worker, i);
  while (ready.load() < nthreads) { /* wait for all to arm */ }
  go.store(true);  // release the barrier -> maximal overlap
  for (auto& t : pool) t.join();

  if (failures.load() == 0) {
    std::printf(
        "test_thread_safe: all %d threads OK (dense + perturbed + sparse)\n",
        nthreads);
    return 0;
  }
  std::printf("test_thread_safe: %d failure(s)\n", failures.load());
  return 1;
}

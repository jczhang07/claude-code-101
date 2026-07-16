# BQPD-CPP port status

Thread-safe C++ port of Fletcher's BQPD (dense + sparse). Branch: `feat/bqpd-cpp-dense`.
Plan: `~/.claude/plans/develop-a-thread-safe-c-humming-thunder.md`.

## FULL PORT COMPLETE ✅ — reproduces avgas.d AND avgas.s bit-exactly

Both paths reproduce the original Fortran golden output, **max abs diff 0** on x,
active set, and multipliers vs the Fortran:
- **Dense (avgas.d):** objective -4.4832193648529595, active set [8 9 16 17 10], 7 pivots.
- **Sparse (avgas.s):** objective -4.4832193648529604, active set [8 9 16 17 10], 7 pivots.
  (Objective differs from dense only in the last digit — arithmetic ordering.)

Thread-safety proven: 16 threads running a **mix of dense + perturbed-dense +
sparse** solves concurrently all pass, and the run is **ThreadSanitizer-clean**
(`-DBQPD_TSAN=ON`) — proving dense and sparse share no global state.

### Build & test
```
make golden          # dense Fortran golden -> reference/golden/avgas.d.out
make -C reference golden-sparse   # sparse Fortran golden -> avgas.s.out
make test            # cmake build + ctest: util, golden_dense, golden_sparse,
                     #   thread_safe (mixed dense+sparse)  -> all pass
./cpp/build/qp_driver_d src/avgas 4 -1     # dense example
./cpp/build/qp_driver_s src/avgas 4 -1     # sparse example
# thread-safety gate:
cmake -S cpp -B cpp/build-tsan -DBQPD_TSAN=ON && cmake --build cpp/build-tsan \
  && ./cpp/build-tsan/test_thread_safe     # race-clean (dense+sparse)
```

## What's ported (all tested)
- **Scaffold**: `cpp/CMakeLists.txt` (opts BQPD_SINGLE/BQPD_BOUNDS/BQPD_TSAN),
  top-level `Makefile`, `NOTICE` (AI + Dundee copyright), `.gitignore`.
- `config.hpp` (bqpd_real + always-double accum_t + dble()), `array_view.hpp`
  (1-based View1<>, RView/IView, column-major AView).
- `util.cpp` (util.f) — tested incl. packed-triangular rsol/rtsol.
- `context.hpp` — SolverContext = all COMMONs (dense + sparse /sparsec/ + sparse
  /factorc/ extras); `reset()` = block data defaults.
- `matrix_a.hpp` + `dense_a.cpp` (denseA.f) — MatrixA interface + DenseA.
- `matrix_a.hpp` + `sparse_a.cpp` (sparseA.f) — SparseA (CSC via la(0:*)) + the
  sparse-private `aiscpri2`.
- `factorization.hpp` + `dense_l.cpp` (denseL.f) — Factorization interface + DenseL
  (Fletcher-Matthews L-Implicit-U, moving-centre triangle).
- `factorization.hpp` + `sparse_l.cpp` (sparseL.f, ~2100 lines) — SparseL: Tarjan
  +spk1 ordering (order/re_order), skyline factor/re_factor, Fletcher-Matthews
  update_L, and the row-spike heap (newslot/erase/trim).
- `auxil.cpp` (auxil.f) — reduced-Hessian recursion routines.
- `bqpd.cpp` (bqpd.f) — main solver + helpers; GOTO web preserved as labels.
- `examples/dense_problem.hpp` / `sparse_problem.hpp` — Fortran list-directed
  parser + self-contained *Problem::solve() (own all buffers -> concurrency-safe).
- `examples/qp_driver_d.cpp` / `qp_driver_s.cpp` — dense/sparse drivers.
- `tests/` — test_util, test_golden_dense, test_golden_sparse, test_thread_safe
  (mixed dense+sparse).

## Design invariants held
- No file-scope mutable globals. All former COMMON state in SolverContext, passed
  by ref as first arg to every routine → thread-safe by construction (TSan-verified
  with dense+sparse running concurrently).
- OO flexibility preserved: abstract MatrixA / Factorization; dense & sparse are
  subclasses. bqpd.cpp was written once against the abstract types and needed **no
  changes** to add the sparse path — link-time polymorphism became runtime dispatch.
  SparseL dynamic_casts MatrixA& to SparseA& for the ops that read raw structure.
- Ports are line-for-line auditable (1-based views, column-major, 0-based IView0
  for sparse la(0:*), comments cite Fortran line numbers). `src/` Fortran pristine.

## Not done (future)
- Stretch: integrate with UNO (github.com/cvanaret/Uno) and confirm it reproduces
  the same results.
- Single-precision (`-DBQPD_SINGLE`) build is wired but untested against a golden
  (would need a single-precision Fortran reference). The `del`/`test` accumulators
  in the Fletcher-Matthews updates were written to preserve double accumulation.

## Guardrails
- **Licensing UNRESOLVED** (Copyright U. of Dundee / Fletcher; derivative work).
  Do NOT push/publish without project owner's sign-off (an earlier push was rejected).
  Commit only when the user asks; work stays on the feature branch.
- Manual built to `src/bqpd.pdf` (from `pdflatex src/bqpd.tex`).

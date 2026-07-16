# BQPD-CPP: thread-safe C++ port of BQPD.
# Original: Copyright, University of Dundee (R. Fletcher), June 1996.
# AI-assisted translation / derivative work. See ../NOTICE.

cmake_minimum_required(VERSION 3.16)
project(bqpd_cpp CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

# ---- Options ---------------------------------------------------------------
# BQPD_SINGLE only selects which precision the `bqpd` alias (and the example
# drivers) use by default -- BOTH bqpd_double and bqpd_single are always built,
# so a consumer can link either, or both, from the same source set.
option(BQPD_SINGLE  "Make the `bqpd` alias/drivers single precision (float)"  OFF)
option(BQPD_BOUNDS  "Enable 1-based View bounds checking (debug aid)"         OFF)
option(BQPD_TSAN    "Build with ThreadSanitizer (thread-safety gate)"         OFF)

# ---- Libraries -------------------------------------------------------------
# Core solver + dense (Phase A) and sparse (Phase B) representations/factors.
# The precision is a compile-time switch (bqpd_real = float | double), so we
# build the SAME sources twice into two libraries that differ only by the
# BQPD_SINGLE define. This is the "dual-library" variant: no template churn,
# and a program can link bqpd_double, bqpd_single, or both.
set(BQPD_SOURCES
  src/util.cpp
  src/dense_a.cpp
  src/dense_l.cpp
  src/sparse_a.cpp
  src/sparse_l.cpp
  src/auxil.cpp
  src/bqpd.cpp
)

# Build one precision variant. `single` ON => define BQPD_SINGLE (float).
function(bqpd_add_library name single)
  add_library(${name} ${BQPD_SOURCES})
  target_include_directories(${name} PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include)
  if(single)
    target_compile_definitions(${name} PUBLIC BQPD_SINGLE)
  endif()
  if(BQPD_BOUNDS)
    target_compile_definitions(${name} PUBLIC BQPD_BOUNDS)
  endif()
  if(BQPD_TSAN)
    target_compile_options(${name} PUBLIC -fsanitize=thread -g -O1)
    target_link_options(${name}    PUBLIC -fsanitize=thread)
  endif()
endfunction()

bqpd_add_library(bqpd_double OFF)
bqpd_add_library(bqpd_single ON)

# `bqpd` is an alias to the default-precision library (double unless BQPD_SINGLE
# is set), so existing consumers that link `bqpd` keep working and honor the
# option. Link bqpd_double / bqpd_single directly to pin a precision.
if(BQPD_SINGLE)
  add_library(bqpd ALIAS bqpd_single)
else()
  add_library(bqpd ALIAS bqpd_double)
endif()

# Path to the bundled avgas example (dense/sparse share the basename).
set(AVGAS_BASE "${CMAKE_CURRENT_SOURCE_DIR}/../src/avgas")

# ---- Example drivers -------------------------------------------------------
add_executable(qp_driver_d examples/qp_driver_d.cpp)
target_link_libraries(qp_driver_d PRIVATE bqpd)
add_executable(qp_driver_s examples/qp_driver_s.cpp)
target_link_libraries(qp_driver_s PRIVATE bqpd)
if(BQPD_TSAN)
  target_compile_options(qp_driver_d PRIVATE -fsanitize=thread)
  target_link_options(qp_driver_d PRIVATE -fsanitize=thread)
  target_compile_options(qp_driver_s PRIVATE -fsanitize=thread)
  target_link_options(qp_driver_s PRIVATE -fsanitize=thread)
endif()

# ---- Tests -----------------------------------------------------------------
enable_testing()
find_package(Threads REQUIRED)

add_executable(test_util tests/test_util.cpp)
target_link_libraries(test_util PRIVATE bqpd)
add_test(NAME util COMMAND test_util)

add_executable(test_golden_dense tests/test_golden_dense.cpp)
target_link_libraries(test_golden_dense PRIVATE bqpd)
target_compile_definitions(test_golden_dense PRIVATE AVGAS_BASE="${AVGAS_BASE}")
add_test(NAME golden_dense COMMAND test_golden_dense)

add_executable(test_golden_sparse tests/test_golden_sparse.cpp)
target_link_libraries(test_golden_sparse PRIVATE bqpd)
target_compile_definitions(test_golden_sparse PRIVATE AVGAS_BASE="${AVGAS_BASE}")
add_test(NAME golden_sparse COMMAND test_golden_sparse)

add_executable(test_thread_safe tests/test_thread_safe.cpp)
target_link_libraries(test_thread_safe PRIVATE bqpd Threads::Threads)
target_compile_definitions(test_thread_safe PRIVATE AVGAS_BASE="${AVGAS_BASE}")
if(BQPD_TSAN)
  target_compile_options(test_thread_safe PRIVATE -fsanitize=thread)
  target_link_options(test_thread_safe PRIVATE -fsanitize=thread)
endif()
add_test(NAME thread_safe COMMAND test_thread_safe)

# Smoke test for the single-precision library: compiled with BQPD_SINGLE and
# linked against bqpd_single, so it exercises the float variant end-to-end.
add_executable(test_single tests/test_single.cpp)
target_link_libraries(test_single PRIVATE bqpd_single)
target_compile_definitions(test_single PRIVATE BQPD_SINGLE
                           AVGAS_BASE="${AVGAS_BASE}")
add_test(NAME single COMMAND test_single)

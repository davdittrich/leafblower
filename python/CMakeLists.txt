cmake_minimum_required(VERSION 3.18)
project(leafblower_python CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

find_package(pybind11 2.11 REQUIRED)
# If building manually: cmake -Dpybind11_DIR=$(python -m pybind11 --cmakedir) ..
# scikit-build-core sets this automatically via pyproject.toml.

# --- Hermetic feature detection (CR-E1) ---------------------------------------
# Reproduce ./configure's probes so the Python build generates its OWN
# lbw_config.h instead of depending on R's gitignored, machine-specific header.
# LBW_HAS_GLIBC_MVEC gates the AVX2 code in lbw_math.hpp. It decides R-Python parity, so it is probed.
include(CheckCXXSourceRuns)

# LBW_HAS_GLIBC_MVEC: glibc libmvec _ZGVdN4v_exp (AVX2, 4-wide double exp).
# Mirrors configure's mvec_test.cpp: compile+link+run
# with -mavx2 -lm -lmvec. Only meaningful on x86_64 (intrinsics are x86-only).
set(LBW_HAS_GLIBC_MVEC 0)
if(CMAKE_SYSTEM_PROCESSOR MATCHES "x86_64|AMD64")
    set(CMAKE_REQUIRED_FLAGS "-mavx2")
    set(CMAKE_REQUIRED_LIBRARIES "-lm" "-lmvec")
    check_cxx_source_runs(
        "#include <immintrin.h>\nextern \"C\" __m256d _ZGVdN4v_exp(__m256d);\nint main(){if(!__builtin_cpu_supports(\"avx2\"))return 1;__m256d x=_mm256_set1_pd(1.0);__m256d r=_ZGVdN4v_exp(x);volatile double s=((double*)&r)[0];return s>0.0?0:1;}"
        LBW_MVEC_OK)
    unset(CMAKE_REQUIRED_FLAGS)
    unset(CMAKE_REQUIRED_LIBRARIES)
    if(LBW_MVEC_OK)
        set(LBW_HAS_GLIBC_MVEC 1)
    endif()
endif()

configure_file(${CMAKE_CURRENT_SOURCE_DIR}/lbw_config.h.in
               ${CMAKE_CURRENT_BINARY_DIR}/generated/lbw_config.h @ONLY)
message(STATUS "leafblower hermetic lbw_config.h: GLIBC_MVEC=${LBW_HAS_GLIBC_MVEC}")

# LBW_SRC_DIR: a real repo checkout has src/ as a sibling of python/ (../src). An sdist
# build cannot reach outside the python/ project root, so pyproject.toml's
# [tool.scikit-build.sdist.force-include] vendors ../src's tracked contents under a
# src/ subdirectory instead -- detect which layout is present and resolve accordingly.
if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/../src/c_api.cpp")
    set(LBW_SRC_DIR ../src)
else()
    set(LBW_SRC_DIR src)
endif()

# Sources: all src/*.cpp EXCEPT r_bridge.cpp (includes Rinternals.h unavailable here)
set(CORE_SOURCES
    ${LBW_SRC_DIR}/c_api.cpp
    ${LBW_SRC_DIR}/calib_linalg.cpp
    ${LBW_SRC_DIR}/calib_validate.cpp
    ${LBW_SRC_DIR}/cell_table.cpp
    ${LBW_SRC_DIR}/chebyshev.cpp
    ${LBW_SRC_DIR}/greenkhorn.cpp
    ${LBW_SRC_DIR}/greg.cpp
    ${LBW_SRC_DIR}/oris.cpp
    ${LBW_SRC_DIR}/oris_trajectory.cpp
    ${LBW_SRC_DIR}/oris_finalize.cpp
    ${LBW_SRC_DIR}/logit_calib.cpp
    ${LBW_SRC_DIR}/newton_calib.cpp
    ${LBW_SRC_DIR}/raking.cpp
    ${LBW_SRC_DIR}/sinkhorn.cpp
    ${LBW_SRC_DIR}/design_effect.cpp
    ${LBW_SRC_DIR}/validation.cpp
)

# _bindings.cpp stays first: the linker keeps the first copy of a shared inline function, here one without AVX2.
pybind11_add_module(_leafblower
    leafblower/_bindings.cpp
    ${CORE_SOURCES}
)

# CR-E1: the CMake-generated hermetic header comes FIRST. It is also force-
# included below so that a stale, R-generated ../src/lbw_config.h (quote-includes
# `#include "lbw_config.h"` resolve to the source file's own directory first)
# cannot shadow it — the force-include sets the LBW_CONFIG_H guard so any later
# `#include "lbw_config.h"` finding the src/ copy is a no-op.
target_include_directories(_leafblower PRIVATE ${CMAKE_CURRENT_BINARY_DIR}/generated ${LBW_SRC_DIR})
target_compile_options(_leafblower PRIVATE -include ${CMAKE_CURRENT_BINARY_DIR}/generated/lbw_config.h)
target_compile_definitions(_leafblower PRIVATE LBW_NO_R)
find_package(LAPACK REQUIRED)
target_link_libraries(_leafblower PRIVATE ${LAPACK_LIBRARIES})
target_compile_options(_leafblower PRIVATE -O3)
# Deliberate asymmetry with the R build (phase-02 SC2, leafblower-qzto): R's
# Makevars.in/configure set NO -O level of their own (CRAN's
# tools:::.check_make_vars rejects -O* in PKG_CXXFLAGS; R supplies the
# user/site level via $(CXXFLAGS) instead), so R defaults to whatever -O the
# user's toolchain/Makevars provides. Python has no such CRAN constraint, so
# this hard-sets -O3 directly. Not equalized -- see CLAUDE.md and
# python/leafblower/test_solver_parity.py's header for what the R↔Python
# parity tolerances bound as a result.
# The AVX2 intrinsics in lbw_math.hpp need -mavx2. Only the solver sources get it, so that the module
# can load on a CPU without AVX2 and report that (PYBIND11_MODULE in _bindings.cpp).
if(LBW_HAS_GLIBC_MVEC)
    set_source_files_properties(${CORE_SOURCES} PROPERTIES COMPILE_OPTIONS -mavx2)
endif()

install(TARGETS _leafblower LIBRARY DESTINATION leafblower)

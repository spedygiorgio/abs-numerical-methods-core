cmake_minimum_required(VERSION 3.18)
# The version is that of the C interface (include/abspack.h), see docs/C_API.md.
project(abspack VERSION 2.0.0 LANGUAGES C CXX)
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()
option(ABSPACK_BUILD_TESTS "build the test programs" ON)
option(ABSPACK_BUILD_EXAMPLES "build the examples and benchmarks" ON)

# The header-only C++ core.
add_library(absla INTERFACE)
target_include_directories(absla INTERFACE ${CMAKE_CURRENT_SOURCE_DIR}/include)
# Optional multithreading of the blocked LX (blocked_lx.hpp) through OpenMP.
find_package(OpenMP QUIET)
if(OpenMP_CXX_FOUND)
  target_link_libraries(absla INTERFACE OpenMP::OpenMP_CXX)
endif()
# Optional: tune for the build machine (SIMD).  cmake -DABSLA_NATIVE=ON
option(ABSLA_NATIVE "compile with -march=native" OFF)
if(ABSLA_NATIVE)
  target_compile_options(absla INTERFACE -O3 -march=native)
endif()

# Programs and DLLs in one folder: that is where Windows programs look for their DLLs.
if(CMAKE_SOURCE_DIR STREQUAL PROJECT_SOURCE_DIR)
  set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR})
endif()

# The compiled library with the C interface (target abspack), usable from any language.
include(cmake/abspack.cmake)

if(ABSPACK_BUILD_TESTS)
  enable_testing()
  add_subdirectory(tests)
endif()
if(ABSPACK_BUILD_EXAMPLES)
  add_subdirectory(examples)
endif()

# Multistep and quasi-Newton nonlinear ABS (nonlinear_multistep.hpp)
add_executable(test_nonlinear_multistep tests/test_nonlinear_multistep.cpp)
target_link_libraries(test_nonlinear_multistep absla)
add_test(NAME test_nonlinear_multistep COMMAND test_nonlinear_multistep)

add_executable(benchmark_nonlinear_multistep examples/benchmark_nonlinear_multistep.cpp)
target_link_libraries(benchmark_nonlinear_multistep absla)

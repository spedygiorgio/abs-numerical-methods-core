# Tests of the header-only core: one program each, no framework needed (testing.hpp).
foreach(name
    test_abs
    test_generic
    test_core
    test_subclasses
    test_least_squares
    test_kkt
    test_incremental
    test_blocked
    test_limited_memory
    test_krylov
    test_sparse_lx
    test_kkt_sparse
    test_craig
    test_conjugate_type         # Abaffy and Spedicato 1989, chapter 8
    test_reprojection           # Abaffy 2016 and 2017, Abaffy and Moriggia 2024
    test_nonlinear
    test_nonlinear_block
    test_nonlinear_multistep
    test_nonlinear_difference
    test_nonlinear_robust
    test_simplex
    test_randomised
    test_truncated
    test_banded
    test_banded_qr
    test_nonlinear_quasi_newton
    test_nonlinear_least_squares
    test_plss    # PLSS (Brust-Saunders 2023) = scaled ABS method
    test_normal_equations
    test_lp
    test_implicit_qr
    test_iterative_refinement
    test_block_huang
    test_two_step
    test_optimal_scaling
    test_stochastic
    test_diophantine
    test_integer_inequalities   # Esmaeili, Mahdavi-Amiri and Spedicato 2001
    test_sparse_secant          # Spedicato and Zhao 1993
    test_smith   # Smith normal form, Golpar-Raboky and Mahdavi-Amiri 2012
    test_xia
    test_qp
    test_feasible_direction
    test_rank_one)
  add_executable(${name} ${name}.cpp)
  target_link_libraries(${name} absla)
  add_test(NAME ${name} COMMAND ${name})
endforeach()

# Linear inequalities: the explicit solution (ESM04) and the two-stage method (MCM07)
foreach(name test_explicit_inequalities test_linear_inequalities)
  add_executable(${name} ${name}.cpp)
  target_link_libraries(${name} absla)
  add_test(NAME ${name} COMMAND ${name})
endforeach()

# The kernels of the compiled library against the header-only algorithms.  The library hides its
# internal functions, so the sources are compiled into the test, once per matrix product.
set(kernel_sources test_kernels.cpp ../src/kernels.cpp ../src/blas.cpp)
add_executable(test_kernels_builtin ${kernel_sources})
target_include_directories(test_kernels_builtin PRIVATE ../src)
target_link_libraries(test_kernels_builtin absla)
add_test(NAME test_kernels_builtin COMMAND test_kernels_builtin)
if(ABSPACK_HAVE_BLAS)
  add_executable(test_kernels_blas ${kernel_sources})
  target_include_directories(test_kernels_blas PRIVATE ../src)
  target_compile_definitions(test_kernels_blas PRIVATE ABSPACK_HAVE_BLAS)
  target_link_libraries(test_kernels_blas absla ${ABSPACK_BLAS_LIBRARIES})
  add_test(NAME test_kernels_blas COMMAND test_kernels_blas)
endif()

# The C interface, from a program written in C: it links the library as any user would.
add_executable(test_c_api test_c_api.c)
set_target_properties(test_c_api PROPERTIES C_STANDARD 99 C_STANDARD_REQUIRED ON C_EXTENSIONS OFF)
target_link_libraries(test_c_api abspack)
if(UNIX)
  target_link_libraries(test_c_api m)
endif()
add_test(NAME test_c_api COMMAND test_c_api)

# Random and degenerate problems for both libraries, looking for wrong results returned as good ones.
add_executable(test_robustness test_robustness.cpp)
target_link_libraries(test_robustness absla abspack)
add_test(NAME test_robustness COMMAND test_robustness)

# Reads and writes outside the arrays, memory that ends in the middle of a call.
add_executable(test_memory test_memory.cpp)
target_link_libraries(test_memory absla abspack)
add_test(NAME test_memory COMMAND test_memory)

# Single precision and complex numbers in the C interface.
add_executable(test_number_types test_number_types.cpp)
target_link_libraries(test_number_types absla abspack)
add_test(NAME test_number_types COMMAND test_number_types)

# The exported symbols must be exactly those listed in abi/abspack-2.symbols (ELF systems only).
if(BUILD_SHARED_LIBS AND CMAKE_SYSTEM_NAME STREQUAL "Linux" AND CMAKE_NM)
  add_test(NAME abi_symbols COMMAND ${CMAKE_COMMAND}
           -DNM=${CMAKE_NM} -DLIBRARY=$<TARGET_FILE:abspack>
           -DEXPECTED=${PROJECT_SOURCE_DIR}/abi/abspack-2.symbols
           -P ${PROJECT_SOURCE_DIR}/cmake/check_symbols.cmake)
endif()

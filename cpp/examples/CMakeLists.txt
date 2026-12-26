# Examples and benchmarks of the header-only core.
# Eigen, LAPACK and UMFPACK are optional: they are used as terms of comparison when installed.
add_executable(micchelli_fiedler micchelli_fiedler.cpp)
target_link_libraries(micchelli_fiedler absla)
# The example shown on the web site (site/guide.html); keep the two in step.
add_executable(quickstart quickstart.cpp)
target_link_libraries(quickstart absla)
add_executable(paper_benchmarks paper_benchmarks.cpp)
target_link_libraries(paper_benchmarks absla)
add_executable(lx_speed lx_speed.cpp)
target_link_libraries(lx_speed absla)

add_executable(mp93_family_b mp93_family_b.cpp)
target_link_libraries(mp93_family_b absla)

# Phase 4: benchmark against LAPACK and Eigen when they are installed (both optional).
add_executable(benchmark_modern benchmark_modern.cpp)
target_link_libraries(benchmark_modern absla)
find_package(Eigen3 QUIET)
if(Eigen3_FOUND)
  target_link_libraries(benchmark_modern Eigen3::Eigen)
  target_compile_definitions(benchmark_modern PRIVATE HAVE_EIGEN)
endif()
find_library(LAPACKE_LIB lapacke)
find_library(LAPACK_LIB lapack)
if(LAPACKE_LIB AND LAPACK_LIB)
  target_link_libraries(benchmark_modern ${LAPACKE_LIB} ${LAPACK_LIB})
  target_compile_definitions(benchmark_modern PRIVATE HAVE_LAPACKE)
endif()

if(Eigen3_FOUND)
  add_executable(benchmark_niches benchmark_niches.cpp)
  target_link_libraries(benchmark_niches absla Eigen3::Eigen)
endif()

add_executable(benchmark_limited_memory benchmark_limited_memory.cpp)
target_link_libraries(benchmark_limited_memory absla)
if(LAPACKE_LIB AND LAPACK_LIB)
  target_link_libraries(benchmark_limited_memory ${LAPACKE_LIB} ${LAPACK_LIB})
  target_compile_definitions(benchmark_limited_memory PRIVATE HAVE_LAPACKE)
endif()

# Plan part A (krylov.hpp) and part C (sparse.hpp, sparse_lx.hpp)
add_executable(benchmark_iterative benchmark_iterative.cpp)
target_link_libraries(benchmark_iterative absla)
add_executable(benchmark_sparse benchmark_sparse.cpp)
target_link_libraries(benchmark_sparse absla)
if(Eigen3_FOUND)
  target_link_libraries(benchmark_iterative Eigen3::Eigen)
  target_compile_definitions(benchmark_iterative PRIVATE HAVE_EIGEN)
  target_link_libraries(benchmark_sparse Eigen3::Eigen)
  target_compile_definitions(benchmark_sparse PRIVATE HAVE_EIGEN)
endif()
# Optional: SuiteSparse UMFPACK (Ubuntu/Debian: libsuitesparse-dev) as the sparse LU reference.
find_path(UMFPACK_INCLUDE_DIR umfpack.h PATH_SUFFIXES suitesparse)
find_library(UMFPACK_LIB umfpack)
if(UMFPACK_INCLUDE_DIR AND UMFPACK_LIB)
  target_include_directories(benchmark_sparse PRIVATE ${UMFPACK_INCLUDE_DIR})
  target_link_libraries(benchmark_sparse ${UMFPACK_LIB})
  target_compile_definitions(benchmark_sparse PRIVATE HAVE_UMFPACK)
endif()

add_executable(benchmark_kkt_sparse benchmark_kkt_sparse.cpp)
target_link_libraries(benchmark_kkt_sparse absla)
if(Eigen3_FOUND)
  target_link_libraries(benchmark_kkt_sparse Eigen3::Eigen)
  target_compile_definitions(benchmark_kkt_sparse PRIVATE HAVE_EIGEN)
endif()
if(UMFPACK_INCLUDE_DIR AND UMFPACK_LIB)
  target_include_directories(benchmark_kkt_sparse PRIVATE ${UMFPACK_INCLUDE_DIR})
  target_link_libraries(benchmark_kkt_sparse ${UMFPACK_LIB})
  target_compile_definitions(benchmark_kkt_sparse PRIVATE HAVE_UMFPACK)
endif()

add_executable(benchmark_craig benchmark_craig.cpp)
target_link_libraries(benchmark_craig absla)

# Chapter 8 of the 1989 book: Fridman, BiCG, Voyevodin (conjugate_type.hpp) against MINRES, GMRES, LSQR
add_executable(benchmark_conjugate_type benchmark_conjugate_type.cpp)
target_link_libraries(benchmark_conjugate_type absla)
add_executable(benchmark_reprojection benchmark_reprojection.cpp)
target_link_libraries(benchmark_reprojection absla)

# Nonlinear ABS class (nonlinear.hpp) and its comparison with Newton
add_executable(benchmark_nonlinear benchmark_nonlinear.cpp)
target_link_libraries(benchmark_nonlinear absla)
add_executable(benchmark_nonlinear_block benchmark_nonlinear_block.cpp)
target_link_libraries(benchmark_nonlinear_block absla)

# Multistep and quasi-Newton nonlinear ABS (nonlinear_multistep.hpp)
add_executable(benchmark_nonlinear_multistep benchmark_nonlinear_multistep.cpp)
target_link_libraries(benchmark_nonlinear_multistep absla)

# Damping, order of the equations and discretized methods (nonlinear_robust.hpp,
# nonlinear_difference.hpp); compare_minpack.py runs MINPACK on the same problems
add_executable(benchmark_nonlinear_robust benchmark_nonlinear_robust.cpp)
target_link_libraries(benchmark_nonlinear_robust absla)

# Nonlinear least squares: ABS sweeps against Gauss-Newton and Levenberg-Marquardt
add_executable(benchmark_nonlinear_ls benchmark_nonlinear_ls.cpp)
target_link_libraries(benchmark_nonlinear_ls absla)

# The 62 problems of Bodon, Luksan and Spedicato (2001), with their methods and with ours
add_executable(benchmark_large_ls benchmark_large_ls.cpp)
target_link_libraries(benchmark_large_ls absla)

# Normal equations of the second kind A A^T x = b (normal_equations.hpp)
add_executable(benchmark_normal_equations benchmark_normal_equations.cpp)
target_link_libraries(benchmark_normal_equations absla)

# Interior point method for linear programming (linear_programming.hpp) and MPS reader (mps.hpp)
add_executable(benchmark_lp benchmark_lp.cpp)
target_link_libraries(benchmark_lp absla)

# Compact implicit QR with reprojection of search and scaling vectors (implicit_qr.hpp) and
# block modified Huang (block_huang.hpp), with the Bodon 1993 experiment (NATO ASI 434, ch. 11)
add_executable(benchmark_bodon93 benchmark_bodon93.cpp)
target_link_libraries(benchmark_bodon93 absla)
add_executable(benchmark_block_huang_accuracy benchmark_block_huang_accuracy.cpp)
target_link_libraries(benchmark_block_huang_accuracy absla)
add_executable(benchmark_implicit_qr benchmark_implicit_qr.cpp)
target_link_libraries(benchmark_implicit_qr absla)
if(LAPACKE_LIB AND LAPACK_LIB)
  target_link_libraries(benchmark_bodon93 ${LAPACKE_LIB} ${LAPACK_LIB})
  target_compile_definitions(benchmark_bodon93 PRIVATE HAVE_LAPACKE)
  target_link_libraries(benchmark_implicit_qr ${LAPACKE_LIB} ${LAPACK_LIB})
  target_compile_definitions(benchmark_implicit_qr PRIVATE HAVE_LAPACKE)
endif()

# Two equations per step (two_step.hpp): Amini et al. 2004, Asadbeigi et al. 2017
add_executable(benchmark_two_step benchmark_two_step.cpp)
target_link_libraries(benchmark_two_step absla)
if(LAPACKE_LIB AND LAPACK_LIB)
  target_link_libraries(benchmark_two_step ${LAPACKE_LIB} ${LAPACK_LIB})
  target_compile_definitions(benchmark_two_step PRIVATE HAVE_LAPACKE)
endif()

# Optimally conditioned scaling vectors (optimal_scaling.hpp): Spedicato, Yang 1990
add_executable(benchmark_optimal_scaling benchmark_optimal_scaling.cpp)
target_link_libraries(benchmark_optimal_scaling absla)

# Systems with a random right-hand side (stochastic.hpp): Han, Xia, Del Popolo 2001
add_executable(stochastic_systems stochastic_systems.cpp)
target_link_libraries(stochastic_systems absla)

# The compiled library, through its C interface, against LAPACK
add_executable(benchmark_abspack benchmark_abspack.cpp)
target_link_libraries(benchmark_abspack abspack)
if(LAPACK_LIB)
  target_link_libraries(benchmark_abspack ${LAPACK_LIB})
  target_compile_definitions(benchmark_abspack PRIVATE HAVE_LAPACK)
  # The same comparison on matrices of public collections (scripts/get_matrices.py): it needs LAPACK
  add_executable(benchmark_matrices benchmark_matrices.cpp)
  target_link_libraries(benchmark_matrices absla abspack ${LAPACK_LIB})
endif()
add_executable(benchmark_number_types benchmark_number_types.cpp)
target_link_libraries(benchmark_number_types abspack)
if(LAPACK_LIB)
  target_link_libraries(benchmark_number_types ${LAPACK_LIB})
  target_compile_definitions(benchmark_number_types PRIVATE HAVE_LAPACK)
endif()

# Integer ABS methods (diophantine.hpp): growth of the numbers
add_executable(benchmark_diophantine benchmark_diophantine.cpp)
target_link_libraries(benchmark_diophantine absla)

# Linear inequalities (linear_inequalities.hpp): active set, parallel blocks, the published rule
add_executable(benchmark_inequalities benchmark_inequalities.cpp)
target_link_libraries(benchmark_inequalities absla)

# Xia's algorithm: adding and removing constraints, quadratic programs, feasible directions
add_executable(benchmark_active_set benchmark_active_set.cpp)
target_link_libraries(benchmark_active_set absla)

# Change of rank one of the matrix (rank_one.hpp, incremental.hpp)
add_executable(benchmark_rank_one benchmark_rank_one.cpp)
target_link_libraries(benchmark_rank_one absla)

# Simplex method on the Abaffian of implicit LX (simplex_lx.hpp)
add_executable(benchmark_simplex benchmark_simplex.cpp)
target_link_libraries(benchmark_simplex absla)
# Randomised ABS methods against LSQR and randomised Kaczmarz (randomised.hpp)
add_executable(benchmark_randomised benchmark_randomised.cpp)
target_link_libraries(benchmark_randomised absla)
# Truncated ABS methods: convergence against memory (truncated.hpp)
add_executable(benchmark_truncated benchmark_truncated.cpp)
target_link_libraries(benchmark_truncated absla)
# Integer systems and Hermite form against FLINT and PARI.  Only this program uses them, if they are installed
# (Ubuntu: libflint-dev, libpari-dev); FLINT is LGPL and PARI is GPL.
find_library(FLINT_LIB flint)
find_library(GMP_LIB gmp)
find_library(PARI_LIB pari)
add_executable(benchmark_exact_libraries benchmark_exact_libraries.cpp)
target_link_libraries(benchmark_exact_libraries absla)
if(FLINT_LIB AND GMP_LIB)
  target_link_libraries(benchmark_exact_libraries ${FLINT_LIB} ${GMP_LIB})
  target_compile_definitions(benchmark_exact_libraries PRIVATE HAVE_FLINT)
endif()
if(PARI_LIB)
  target_link_libraries(benchmark_exact_libraries ${PARI_LIB})
  target_compile_definitions(benchmark_exact_libraries PRIVATE HAVE_PARI)
endif()
# Smith normal form (smith.hpp) against FLINT and PARI, with the same optional libraries
add_executable(benchmark_smith benchmark_smith.cpp)
target_link_libraries(benchmark_smith absla)
if(FLINT_LIB AND GMP_LIB)
  target_link_libraries(benchmark_smith ${FLINT_LIB} ${GMP_LIB})
  target_compile_definitions(benchmark_smith PRIVATE HAVE_FLINT)
endif()
if(PARI_LIB)
  target_link_libraries(benchmark_smith ${PARI_LIB})
  target_compile_definitions(benchmark_smith PRIVATE HAVE_PARI)
endif()

# Banded and tridiagonal systems (banded.hpp) against LAPACK dgbsv and dgtsv
add_executable(benchmark_banded benchmark_banded.cpp)
target_link_libraries(benchmark_banded absla)
if(LAPACKE_LIB AND LAPACK_LIB)
  target_link_libraries(benchmark_banded ${LAPACKE_LIB} ${LAPACK_LIB})
  target_compile_definitions(benchmark_banded PRIVATE HAVE_LAPACKE)
endif()

# Band matrices with full rows and columns at the end, and matrices full below the diagonal, against LAPACK and KLU
add_executable(benchmark_bordered benchmark_bordered.cpp)
target_link_libraries(benchmark_bordered absla)
if(LAPACKE_LIB AND LAPACK_LIB)
  target_link_libraries(benchmark_bordered ${LAPACKE_LIB} ${LAPACK_LIB})
  target_compile_definitions(benchmark_bordered PRIVATE HAVE_LAPACKE)
endif()
find_library(KLU_LIB klu)
if(UMFPACK_INCLUDE_DIR AND KLU_LIB)   # klu.h is in the same directory as umfpack.h
  target_include_directories(benchmark_bordered PRIVATE ${UMFPACK_INCLUDE_DIR})
  target_link_libraries(benchmark_bordered ${KLU_LIB})
  target_compile_definitions(benchmark_bordered PRIVATE HAVE_KLU)
endif()

# Least squares and minimum norm on band matrices, against LAPACK and SuiteSparseQR
add_executable(benchmark_banded_qr benchmark_banded_qr.cpp)
target_link_libraries(benchmark_banded_qr absla)
if(LAPACKE_LIB AND LAPACK_LIB)
  target_link_libraries(benchmark_banded_qr ${LAPACKE_LIB} ${LAPACK_LIB})
  target_compile_definitions(benchmark_banded_qr PRIVATE HAVE_LAPACKE)
endif()
find_library(SPQR_LIB spqr)
find_library(CHOLMOD_LIB cholmod)
if(UMFPACK_INCLUDE_DIR AND SPQR_LIB AND CHOLMOD_LIB)
  target_include_directories(benchmark_banded_qr PRIVATE ${UMFPACK_INCLUDE_DIR})
  target_link_libraries(benchmark_banded_qr ${SPQR_LIB} ${CHOLMOD_LIB})
  target_compile_definitions(benchmark_banded_qr PRIVATE HAVE_SPQR)
endif()

# Tables 1 and 2 of Abaffy (1991) on five Harwell-Boeing matrices
add_executable(abaffy_harwell_tables abaffy_harwell_tables.cpp)
target_link_libraries(abaffy_harwell_tables absla)

# From the original Bergamo codes: iterative refinement (iterative_refinement.hpp), implicit QR in Gram-Schmidt form,
# deficient rank, KKT variants, limited re-orthogonalisation
add_executable(benchmark_refinement benchmark_refinement.cpp)
target_link_libraries(benchmark_refinement absla abspack)
if(LAPACKE_LIB AND LAPACK_LIB)
  target_link_libraries(benchmark_refinement ${LAPACKE_LIB} ${LAPACK_LIB})
  target_compile_definitions(benchmark_refinement PRIVATE HAVE_LAPACKE)
endif()

# The functions that take one constraint or one equation at a time, through the C interface (level2.hpp)
add_executable(benchmark_blas_level2 benchmark_blas_level2.cpp)
target_link_libraries(benchmark_blas_level2 abspack)

# Integer linear programming with m <= n (integer_inequalities.hpp); scripts/integer_lp_vs_highs.py compares it with HiGHS
add_executable(benchmark_integer_lp benchmark_integer_lp.cpp)
target_link_libraries(benchmark_integer_lp absla)

# Quasi-Newton updates with sparsity and symmetry (sparse_secant.hpp)
add_executable(benchmark_sparse_secant benchmark_sparse_secant.cpp)
target_link_libraries(benchmark_sparse_secant absla)

# solve_qp against quadprog, DAQP and qpOASES.  Only this program uses them: scripts/get_qp_solvers.sh DIR downloads
# and compiles them, then cmake -DQP_SOLVERS_DIR=DIR.  quadprog is GPL and qpOASES is LGPL.
set(QP_SOLVERS_DIR "" CACHE PATH "folder made by scripts/get_qp_solvers.sh")
add_executable(benchmark_qp_solvers benchmark_qp_solvers.cpp)
target_link_libraries(benchmark_qp_solvers absla)
if(QP_SOLVERS_DIR)
  target_include_directories(benchmark_qp_solvers SYSTEM PRIVATE ${QP_SOLVERS_DIR}/include)
  target_link_libraries(benchmark_qp_solvers ${QP_SOLVERS_DIR}/lib/libdaqp.a ${QP_SOLVERS_DIR}/lib/libquadprog.a
                        ${QP_SOLVERS_DIR}/lib/libqpOASES.a)
  target_compile_definitions(benchmark_qp_solvers PRIVATE HAVE_QP_SOLVERS LINUX SOLVER_NONE)
endif()

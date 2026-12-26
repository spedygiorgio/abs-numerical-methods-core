// absla.hpp - umbrella header: include this one file to use the whole library.
//
// ABSLA = "ABS Linear Algebra".  ABS methods (Abaffy, Broyden, Spedicato, 1984) are a family of
// direct methods for linear systems, least squares, KKT systems and more, all obtained from ONE
// general recipe by choosing a few parameters.  See core.hpp for a plain-language explanation.
//
//   matrix.hpp         dense Matrix/Vector and basic operations
//   core.hpp           the general scaled ABS class (solve_generic), reprojection, refinement
//   classic.hpp        fast fixed versions: implicit LU/LX, Huang, modified Huang  (absla::solve)
//   implicit_lx.hpp    compact implicit LU/LX with factors and null space      (solve_implicit)
//   implicit_qr.hpp    compact implicit QR for least squares, with reprojection of search and
//                      scaling vectors                              (implicit_qr_least_squares)
//   block_huang.hpp    block modified Huang, double or float               (solve_block_huang)
//   two_step.hpp       two equations per step, rank-two update of the Abaffian  (solve_two_step)
//   optimal_scaling.hpp  optimally conditioned scaling vectors for any ABS method
//                      (Spedicato-Yang 1990)                 (solve_optimally_conditioned)
//   stochastic.hpp     A xi = eta with a random right-hand side: law of the solution (solve_stochastic)
//   rank_one.hpp       general solution of (A + u v^T) x = b from the one of A x = b, for any scaled
//                      ABS method (Amini 2004); for repeated changes see incremental.hpp
//   subclasses.hpp     named methods of each subclass: Cholesky, CG, QR, GMRES, Craig, ...
//   least_squares.hpp  least-squares and pseudoinverse algorithms of Spedicato & Bodon (1993)
//   iterative_refinement.hpp  all the digits of a double: factors in float or double, residual in twice the
//                      precision                        (solve_refined, least_squares_refined)
//   normal_equations.hpp  A A^T x = b without forming A A^T (interior point methods)
//   linear_programming.hpp  interior point method for LP, with Cholesky or ABS linear algebra
//   explicit_inequalities.hpp  all the solutions of A x <= b (m <= n) with a formula, and the LP
//   linear_inequalities.hpp    a point with A x = b, C x <= d, or a proof that none exists
//   mps.hpp                 reader of MPS files (linear programs)
//   incremental.hpp    equations added, removed or changed one at a time        (IncrementalLx)
//   blocked_lx.hpp     compact implicit LX by blocks of equations   (solve_implicit_blocked)
//   limited_memory.hpp the ABS class with the Abaffian stored as vectors; StreamingHuang
//   kkt.hpp            Kuhn-Tucker (KKT) saddle-point systems
//   xia.hpp            Xia's symmetric algorithm (H_1 = G^-1); rows can be added and removed
//   quadratic_programming.hpp  strictly convex QP (Goldfarb-Idnani = Xia), feasible points (solve_qp)
//   feasible_direction.hpp     smooth f with linear constraints: Wolfe, Rosen, Xia as one ABS class
//   simplex_lx.hpp     simplex method on the Abaffian of implicit LX: primal, dual, sequences of similar problems
//   sparse.hpp         CSR sparse matrices, Matrix Market I/O, model problems (Poisson, ...)
//   randomised.hpp     scaled Huang with random scaling vectors: from randomised Kaczmarz to finite termination
//   truncated.hpp      ABS methods that keep only the last vectors: Kaczmarz, Gauss-Seidel, De la Garza and what lies between
//                      them and the direct methods
//   banded.hpp         banded and tridiagonal systems, implicit LX with a moving window, O(n kl ku) operations
//   banded_qr.hpp      least squares and minimum norm for band and staircase matrices, orthogonal transformations
//   sparse_lx.hpp      implicit LU/LX for sparse matrices, with fill-in and growth statistics
//   sparse_secant.hpp  quasi-Newton updates with sparsity and symmetry, minimisation with a sparse Hessian
//   incomplete_cholesky.hpp  incomplete L L^T of a sparse matrix, to choose H_1 = M^-1 in krylov.hpp and kkt_sparse.hpp
//   kkt_sparse.hpp     large sparse KKT / QP: Huang projector in limited memory + projected CG
//   krylov.hpp         CG, GMRES, LSQR and their ABS forms (ABS-CG, ABS-GMRES, ABS-LSQR)
//   conjugate_type.hpp chapter 8 of the 1989 book: Fridman (symmetric indefinite), Lanczos, Voyevodin, Hegedues-Bodocs (BiCG)
//   nonlinear.hpp      nonlinear ABS class for F(x)=0 (Huang, Brent, Brown/implicit LU) + Newton
//   nonlinear_block.hpp      the scaled BLOCK nonlinear ABS algorithm (chapter 13 of the 1989 book)
//   nonlinear_multistep.hpp  multistep block ABS (N3) and quasi-Newton ABS (N7-N11)
//   nonlinear_difference.hpp  discretized ABS (N4-N6): no derivatives, n(n+1)/2 differences per sweep
//   nonlinear_robust.hpp     damping, order of the equations and fallback step for poor starting points
//   nonlinear_quasi_newton.hpp  the same safeguards for the quasi-Newton methods N8-N11
//   nonlinear_hard_problems.hpp  the 14 MINPACK test systems
//   nonlinear_problems.hpp  test functions of math/0106029 with analytic gradients
//   nonlinear_least_squares.hpp  min ||f(x)||^2: orthogonally scaled ABS sweeps, Gauss-Newton, damping
//   forward_ad.hpp     automatic directional derivatives for the residuals written as a template
//   nonlinear_ls_problems.hpp  More-Garbow-Hillstrom least-squares test problems
//   large_ls_problems.hpp  62 least-squares problems with any number of variables (Luksan and others)
//   bigint.hpp         integers of arbitrary size (no external library), integer matrices
//   diophantine.hpp    integer ABS: all the integer solutions of A x = b, Hermite normal form
//   integer_inequalities.hpp  all the integer solutions of A x <= b (m <= n), integer linear programming
//   smith.hpp          Smith normal form V^T A U = S and the equation x^T B y = b (scaled extended integer ABS)
//   lattice_reduction.hpp  short bases of integer null spaces (exact LLL)
//   interlocking.hpp   generalized ABS: WZ, ZW and octant factorizations, real or integer
//
// NAMES.  The same thing has the same name everywhere:
//   types              CamelCase, acronyms as words (IncrementalLx, LpOptions, KktResult); the options and the
//                      result of solve_something are SomethingOptions and SomethingResult.  Only the values
//                      of an enum keep the spelling of the papers (Method::ImplicitLU).
//   functions, fields  lower_case, except the matrices (A, H, Z) and the mathematical matTvec = A^T v.
//   rank               number of independent equations found
//   dependent_rows     equations that follow from the others, skipped; dependent_steps when a step uses a
//                      combination of the equations and not one of them
//   compatible         false if the system has no solution; then failed_row (failed_step) says where
//   dep_tol, res_tol   tolerances: an equation is dependent; a dependent equation is satisfied
//   tol                accuracy at which an iteration stops (xtol, ftol, gtol, eps_f: on x, f, gradient, |F|)
//   max_iter           limit on the iterations
#pragma once
#include "classic.hpp"
#include "conjugate_type.hpp"
#include "core.hpp"
#include "explicit_inequalities.hpp"
#include "feasible_direction.hpp"
#include "forward_ad.hpp"
#include "implicit_lx.hpp"
#include "banded.hpp"
#include "banded_qr.hpp"
#include "bigint.hpp"
#include "blocked_lx.hpp"
#include "block_huang.hpp"
#include "implicit_qr.hpp"
#include "diophantine.hpp"
#include "integer_inequalities.hpp"
#include "smith.hpp"
#include "incremental.hpp"
#include "interlocking.hpp"
#include "lattice_reduction.hpp"
#include "limited_memory.hpp"
#include "linear_inequalities.hpp"
#include "linear_programming.hpp"
#include "iterative_refinement.hpp"
#include "kkt.hpp"
#include "kkt_sparse.hpp"
#include "krylov.hpp"
#include "least_squares.hpp"
#include "matrix.hpp"
#include "mps.hpp"
#include "large_ls_problems.hpp"
#include "nonlinear.hpp"
#include "nonlinear_block.hpp"
#include "nonlinear_difference.hpp"
#include "nonlinear_hard_problems.hpp"
#include "nonlinear_least_squares.hpp"
#include "nonlinear_ls_problems.hpp"
#include "nonlinear_multistep.hpp"
#include "nonlinear_problems.hpp"
#include "nonlinear_quasi_newton.hpp"
#include "nonlinear_robust.hpp"
#include "normal_equations.hpp"
#include "optimal_scaling.hpp"
#include "quadratic_programming.hpp"
#include "randomised.hpp"
#include "rank_one.hpp"
#include "simplex_lx.hpp"
#include "sparse.hpp"
#include "sparse_lx.hpp"
#include "sparse_secant.hpp"
#include "stochastic.hpp"
#include "subclasses.hpp"
#include "truncated.hpp"
#include "two_step.hpp"
#include "xia.hpp"

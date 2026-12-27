# Changes

The version number is that of the C interface (`cpp/include/abspack.h`). What stays the same between two
versions 2.x is stated in `docs/C_API.md`. The promise covers the C interface only: the C++ headers
`absla/*.hpp` may still change.

## Not yet released

* `absp_dlstsq_refined` (and `solve_refined`, `least_squares_refined` in C++): with a condition number of 1e13 or more, some right-hand
  sides were refused as not converged although the iteration works: 1 in some hundreds at 1e13, 1 in 20 at 5e14. Now they are solved.
  No wrong solution was given, before or now.

## 2.3.0

The C interface of 2.2.0 is unchanged; seven functions and two methods are new.

* `absp_dbanded_solve`: band matrices of any shape and rank, also with some full rows and columns at the end; the band part may be singular.
  `absp_dbanded_rows`: the same with the rows supplied one at a time and never stored, for matrices full below the diagonal. In C++
  `solve_bordered` and `solve_banded_rows`, in Rust `BandShape`.
* `absp_dsparse_lstsq`, `absp_dsparse_minnorm`: least squares and minimum norm for sparse matrices whose nonzeros are close together, by
  orthogonal transformations. In C++ `banded_qr.hpp`, in Rust `Sparse::lstsq` and `Sparse::min_norm`.
* `absp_?minnorm` and `absp_?lstsq`: a matrix whose first rows (or, for least squares of deficient rank, first columns) are
  ill-conditioned all together could be refused as incompatible although it is not, or give a solution of minimum norm that was
  wrong, with a rank too large. The basis is now checked and, when it is doubtful, chosen again with pivoting. In these cases the
  computation takes longer (a 2000 x 500 staircase matrix: about 0.6 s on our machine); elsewhere the time does not change.
* The Rust package `abspack` is on [crates.io](https://crates.io/crates/abspack): `cargo add abspack`.
* `docs/BANDED.md`: comparisons for the functions above, and tables 1 and 2 of Abaffy (1991) computed again.
* `absp_dsparse_krylov` and `absp_dkrylov`: two new methods that store no vectors. `ABSP_FRIDMAN` for symmetric matrices, also
  indefinite, and `ABSP_BICG` for any square matrix (`docs/CONJUGATE_TYPE.md`). In Rust: `Krylov::Fridman` and `Krylov::Bicg`.
* `ABSP_ABS_CRAIG`: far more reliable on ill-conditioned systems (350 of 360 test systems solved, before 221). A direction is projected
  a second time where rounding errors require it, and the method starts again from the point reached when no direction is left.
  On well-conditioned systems it takes up to 13% more products. In C++ `IterativeOptions::reproject_kappa` and `Options::reproject_kappa`,
  the "twice is enough" rule of Abaffy (2016, 2017) and of Abaffy and Moriggia (2024): `docs/REPROJECTION.md`.
* C++: `conjugate_type.hpp`, the methods of chapter 8 of the book by Abaffy and Spedicato (1989) that were missing, preconditioned
  conjugate gradients among them.
* C++: `nonlinear_block.hpp`, the scaled block nonlinear ABS algorithm of chapter 13 of the same book
  (`docs/NONLINEAR_BLOCK.md`).
* `absp_dnonlinear_lstsq` and `solve_nonlinear_least_squares`: a solution where f is zero up to rounding, but not below 1e-14 because its
  terms are large, is now reported as converged. Before, the result was `ABSP_NOT_CONVERGED` with an exact solution.
* `absp_dlstsq_refined` and `least_squares_refined`: when the columns of A differ by more than 1e10 in size, a very small unknown
  could be wrong and the result still reported as converged, also depending on the processor. Now the result is right or is
  reported as not converged (`docs/ITERATIVE_REFINEMENT.md`). These problems take longer; the results of all the others do not change.
* C++: `solve_nonlinear_least_squares` now uses Levenberg-Marquardt unless told otherwise. Before, the default was the ABS variant
  `LsSweep::Predicted`, which solves fewer problems when the starting point is far (48 of 62 against 56, 100 variables). To keep it:
  `opt.sweep = LsSweep::Predicted`. In C the method is always an argument, so nothing changes.
  The Rust function `nonlinear_lstsq`, which has no such argument, now uses Levenberg-Marquardt too.
* C++: `large_ls_problems.hpp`, 62 nonlinear least-squares problems with any number of variables, and `benchmark_large_ls`, which
  repeats the experiments of Bodon, Luksan and Spedicato (2001).
* `absp_dqp_create`, `absp_dqp_next`, `absp_dqp_free`: quadratic programs in sequence, with the same matrices and other right-hand
  sides. Each one starts from the constraints active at the solution before: 1.6 to 5.2 times faster than `absp_dqp` in our tests.
  In C++ and in Rust: `QpSequence`.
* `benchmark_qp_solvers`: `solve_qp` and `QpSequence` against quadprog, DAQP and qpOASES (`docs/QP_SOLVERS.md`).
* `docs/WHITTAKER_HENDERSON.md`: ABS solvers inside the R package WH, on mortality tables. `papers/WISHLIST.md` now also lists the
  comparisons with other software, made and still to make.

## 2.2.0

The C interface of 2.1.0 is unchanged, with one exception: for problems without a solution `absp_dlp` now returns 1 or 8, where it
returned "not converged" (see "Additions").

**C interface**, 23 new functions. Eleven give new methods or methods that so far existed only in C++, twelve other types of number

* `absp_dsparse_solve`: sparse systems of any shape and rank, by the implicit LX algorithm. The solution is checked in all the
  equations and, if rounding errors were too large, computed again with a safer choice of the pivots.
* `absp_dsparse_krylov`, `absp_dkrylov`: CG, GMRES, LSQR, Craig and their ABS forms, for a sparse matrix or for one known only through its
  products with vectors. The residual is computed again from the solution before declaring success.
* `absp_dsparse_kkt`: sparse quadratic programming with few equality constraints.
* `absp_dnonlinear`: systems of nonlinear equations.
* `absp_dnonlinear_lstsq`: nonlinear least squares.
* `absp_dminimize`: minimum of a general smooth function under linear equations and inequalities.
* `absp_dsparse_secant`: quasi-Newton update of a sparse matrix, symmetric or not, positive definite if wanted.
* `absp_dsparse_minimize`: minimum of a function of many unknowns whose Hessian is sparse.
* `absp_iinequalities`, `absp_ilp`: all the integer solutions of `A x <= b`, and integer linear programming, exact, with at most as many
  inequalities as unknowns. New status code 9, `ABSP_DEPENDENT_ROWS`: the rows of `A` are linearly dependent.
* `absp_dnonlinear_lstsq`: also the method of Spedicato and Huang (1992), `ABSP_NLS_COLUMNS`.
* `absp_ssolve`, `absp_sminnorm`, `absp_slstsq`, `absp_snullspace` in single precision, and the same with `c` (single complex) and `z`
  (double complex).
* New status code 7, `ABSP_STOPPED`: a function supplied by the caller asked to stop.

**Additions**

* `absp_dlp` recognises problems without a solution. It returns `ABSP_INCOMPATIBLE` when no point satisfies the constraints and the
  new status `ABSP_UNBOUNDED` (8) when the objective decreases without limit, each with its proof (see `abspack.h`). Before,
  both ended as `ABSP_NOT_CONVERGED`: programs that test for that value must be adapted.
* `absp_dsolve` and `absp_dnullspace`, with the default tolerance, no longer discard equations that look dependent only because of the
  units of the unknowns, and at the end they check the doubtful equations with a certificate that does not depend on the errors
  accumulated during the elimination. Five of the 151 Harwell-Boeing matrices, and three of the four augmented interior point
  systems that failed in the benchmark suite, now have the right rank; on random matrices with graded rows no rank is too high any
  more (29 of 36,000 before). A tolerance given by the caller is applied as before (`docs/ROBUSTNESS.md`).
* Benchmark suite in `benchmarks_suite/`: 139 problems with a known answer, reproducible bit by bit, and the results of ABSPACK and
  LAPACK on all of them.
* Rust package in `rust/`: a safe interface to the whole library, which it compiles by itself. Not yet on crates.io.

**Speed**

* `absp_dlp`, `absp_dqp`, `absp_dfeasible`, `absp_dstochastic` and the streams use the BLAS. For n = 400 on one thread they take from 30% to 60% of
  the previous time; small problems take the same time as before (table in `docs/C_API.md`).
* `absp_dlstsq` and `absp_dminnorm` take 25% to 50% less time: the second projection of the modified Huang method is done only for the vectors
  that need it. The loss of orthogonality is measured while the method runs, so the accuracy does not change.
* Integer systems and Hermite form (`absp_isolve`, `absp_ihermite`) take about 30% less time, with the same results. Comparison
  with FLINT and PARI in `docs/INTEGER_ABS.md`.
* C++: `StreamingHuang::row_space_basis()` returns a `Matrix`, one vector per row.

**Corrections**

* `absp_dlstsq_refined` and `least_squares_refined` could declare success with a wrong unknown when the rows and columns of `A` have
  very different scales: error 0.1 on a system from the linear program ADLITTLE, condition number 6e34. Convergence is now checked also on
  the unknowns of the user, not only on the scaled ones. `change` too now refers to both, so it can be larger than before. Some extremely
  ill-conditioned problems that were solved to 12 digits now return `ABSP_NOT_CONVERGED`, with a solution of about the same accuracy.
* `absp_dfeasible` and `absp_dqp` returned a wrong answer as a success when all the data were very small (from about 1e-10
  down): the violation accepted contained a constant. Now it is proportional to the data, so the units do not matter.
* `absp_dqp` with an ill-conditioned `G` could declare compatible constraints impossible (up to one problem in five when all the
  constraints pass through the same point and the condition number is 1e8). The multipliers of the inequalities are never negative, not even by a
  rounding error.
* `absp_dfeasible` ended rarely (about 1 problem in 200,000) as not converged when a constraint without unknowns followed one that
  depends on the equations. More rarely, with equations that fix some unknowns, it declared impossible a system that has solutions.
* Reads and writes outside the arrays, with unusual arguments (`docs/ROBUSTNESS.md`, section 4). In 2.1.0: `absp_dstream_rank_one` on a
  stream without equations and with `dep_tol` >= 1; `absp_dstream_add` and `absp_dfeasible` with `dep_tol` = 0 or numbers near the limits of
  double precision; `absp_ihermite` with no rows and 2^32 columns or more.
* `absp_dlp` and `absp_dstochastic` answered "internal error" on data that are only unusual. `absp_dlp`: an upper bound that vanishes
  when the data are scaled; now `ABSP_NOT_CONVERGED`. `absp_dstochastic`: redundant equations with `dep_tol` close to 0 (also with
  small integers; with `ABSP_STOCH_CONDITIONAL` it wrongly blamed the covariance), equations in very different units, rows whose norm
  overflows; now these are solved.
* A stream whose change was interrupted by the end of memory now refuses every other call (`ABSP_NO_MEMORY`): its arrays could
  disagree.

**`absla` headers**

* `sparse_secant.hpp`: quasi-Newton updates with sparsity and symmetry (Spedicato and Zhao 1993), with an order of the rows that finds a
  solution whenever one exists, and `minimize_sparse` (`docs/SPARSE_SECANT.md`).
* `integer_inequalities.hpp`: integer inequalities and integer linear programming with m <= n (Esmaeili, Mahdavi-Amiri and Spedicato
  2001; `docs/INTEGER_ABS.md`).
* `nonlinear_least_squares.hpp`: `LsSweep::Columns` checked against the algorithm QR-LSQ of Spedicato and Huang (1992): the same iterates.
* `smith.hpp`: Smith normal form of an integer matrix by the scaled extended integer ABS algorithm (Golpar-Raboky and
  Mahdavi-Amiri 2012), and integer solutions of x^T B y = b. The conjecture on which the paper's Algorithm 5 rests is false
  in about 4 cases in 10,000: the result is checked and computed in another way when needed (`docs/SMITH_NORMAL_FORM.md`).
* `solve_kkt_projected_cg` could go on until `max_iter` when `g` is a combination of the constraints (for example `g = 0`):
  the residual was compared with the projection of `g` alone, which is then zero.
* The ABS forms of the iterative methods return the best point met when they do not converge. On very ill-conditioned
  problems they could diverge until overflow and return NaN.
* `gmres` returned NaN for some singular matrices.
* The nonlinear solvers took a point where all the equations are NaN (for example the logarithm of a negative number)
  for a solution. Now it counts as a point to avoid.
* `minimize_linear_constraints`, Xia's method: the stopping test no longer depends on the units. With gradients of about 1e-12 it accepted
  the starting point, and with |x| of about 1e-9 it could hold constraints that were not active and return a wrong minimum as a success. Its
  line search accepts points where the function is not defined. New results `Undefined` and `NoStart`.
* New fields `IterativeResult::indefinite` and `SparseKktResult::indefinite`.
* `absla::solve_quasi_newton_robust` (`nonlinear_quasi_newton.hpp`): the quasi-Newton ABS methods and Broyden from
  poor starting points. From 600 random points they solve 442 to 507 problems instead of 90 to 200
  (`docs/NONLINEAR_ROBUST.md`).
* `solve_kkt_projected_cg` (and `absp_dsparse_kkt`) is preconditioned: H_1 = M^-1, with M an incomplete Cholesky factorization of `G`
  (`incomplete_cholesky.hpp`). From 4 to 30 times fewer iterations on most matrices, about 5 times less time (README). The
  convergence is now judged on the residual computed again from the solution.
* `PreconditionedMatrix` gives the same preconditioner to the methods of `krylov.hpp`, ABS forms included.
* `absla::solve_refined`: a singular matrix could be taken for a regular one, with a wrong rank and `converged = true`
  (189 cases in 4000 integer matrices of rank n-1).
* `absla::solve_refined`: when factors in `float` are not enough they are used as a preconditioner for GMRES, before
  factorising again in `double`. Up to about half the time if few singular values are small, about 10% more otherwise
  (`docs/ITERATIVE_REFINEMENT.md`).
* `absla::solve_banded` and `absla::solve_tridiagonal` (`banded.hpp`): O(n kl ku) operations, about as fast as LAPACK on narrow
  bands (README, "Banded systems").
* `absla::solve_truncated` (`truncated.hpp`): ABS methods with limited memory used as iterative methods, from Kaczmarz, Gauss-Seidel
  and De la Garza to the direct ones (`docs/TRUNCATED.md`).
* `solve_randomised` (`randomised.hpp`): scaled Huang with random scaling vectors and limited memory, from randomised Kaczmarz to finite
  termination (`docs/RANDOMISED.md`).
* `solve_simplex` and `SimplexLx` (`simplex_lx.hpp`): simplex method on the Abaffian of implicit LX, with restart for sequences of
  similar problems (`docs/SIMPLEX_LX.md`).
* `solve_nonlinear_least_squares`: option `second_order`, which learns the second-order term that Gauss-Newton neglects. With a
  large residual at the minimum the work falls by a factor 2 to 5 (`docs/NONLINEAR_LEAST_SQUARES.md`).

**Documentation**

* The documents in `docs/` on the single methods, on robustness and on the measurements are now in English (they were in
  Italian). The Italian text stays in the git history. Only `docs/ANALISI_VANTAGGI_E_EREDITA.md`, which is not in the release
  archives, is still in Italian.

## 2.1.0

The C interface of 2.0.0 is unchanged: programs compiled with it run with this version. Some of its functions now
give better answers in difficult cases (see "Corrections"), and a few C++ names have changed.

**Corrections** (`docs/ROBUSTNESS.md`)

* Rank of random matrices of deficient rank: `absp_dsolve` judged it wrongly in about 1 case out of 1000 for
  n = 100 and 1 out of 100 for n = 300, and then returned a wrong solution as a success. Equations whose new part
  is small now wait until the others have been processed. No error in 24,500 matrices, same speed. When a system
  has many basic solutions, `absp_dsolve` may return a different one from 2.0.0.
* Data near the limits of double precision (above about 1e155 or below 1e-160): the rank was 0 and the status could
  be a success.
* `absp_dlp`: costs or right-hand sides expressed in very small units gave a point far from the optimum as optimal.
* `absp_dkkt`: a matrix that is singular on the null space of the constraints could pass unnoticed because of
  rounding, with a solution of the order of 1e16.
* `absla::solve_linear_inequalities`: a false proof of infeasibility when the equations alone fix an unknown.
* `absla` headers: the same corrections for extreme data; a starting point far from the solution no longer makes a
  redundant equation look incompatible; a contradiction in an equation in small units is no longer hidden by a large
  right-hand side of another one; `IncrementalLx` recovers its accuracy after an ill-conditioned matrix
  (it stores n^2 more numbers); a matrix whose size overflows is refused.
* `absla::least_squares_min_norm` lost accuracy like cond(A)^2 (no correct digit at 1e10). It now uses Algorithm 5 of
  Spedicato-Bodon 1993 and is as accurate as LAPACK `dgelsd`. The old algorithm is `least_squares_extended_system`.
* `absla::solve_implicit` with column pivoting could stop at an equation whose new part is just above the tolerance.
* The default tolerance for dependence of the streams is now 1e-10. They must take the equations in the order given,
  and with 1e-11 the rank was wrong in about 2 random matrices of deficient rank out of 1000.

**Names in the `absla` headers.** The rules are at the top of `absla/absla.hpp`.

* Types: `IncrementalLx`, `SparseLxOptions`, `SparseLxResult`, `ProjectedCgOptions`, `GeneralizedAbsResult`,
  `RankOneResult` (was `RankOneSolution`). The old names still work, with a warning.
* Fields, without the old name: `KktResult::compatible` and `SparseKktResult::compatible` (were `ok`),
  `NormalEquationsResult::dependent_rows` (`redundant_rows`), `DiophantineResult::dependent_rows` and `failed_row`
  (`redundant`, `failed_equation`), `LpOptions::max_iter` (`max_iterations`), `NonlinearOptions::xtol` (`tol_x`).

**C interface**, 13 new functions

* `absp_dqp`: convex quadratic programming with equations and inequalities.
* `absp_dfeasible`: a point that satisfies equations and inequalities, or a proof that none exists.
* Streams of the new kind `ABSP_STREAM_EDITABLE`: `absp_dstream_remove`, `absp_dstream_rank_one` and
  `absp_dstream_set_rhs` remove an equation, change the matrix by a rank-one term and replace the right-hand sides.
* `absp_isolve`, `absp_ihermite`: integer solutions and Hermite normal form, exact. The results are objects of the new
  type `absp_integers`, which holds numbers of any size.
* `absp_dlstsq_refined`: least squares, minimum norm or square systems of full rank, correct to about 15 digits.
* `absp_dstochastic`: mean and covariance of the solution of a system with a random right-hand side.
* New status codes 4, 5 and 6.

**Python package**

* Moved to its own repository, [abs-numerical-methods-python](https://github.com/spedygiorgio/abs-numerical-methods-python),
  with its own changelog.

**`absla`, header-only C++17 library**

* Ideas from the original Bergamo codes, implemented from the formulas (`docs/ITERATIVE_REFINEMENT.md`): iterative
  refinement with factors in `float` or `double` (`solve_refined`, `least_squares_refined`); implicit QR in the form of 1989
  (`gram_schmidt`) and with minimum norm (`min_norm`); `implicit_lx_least_squares`; CG and Craig with limited
  re-orthogonalisation (`reorth_vectors`, `reorth_first`); `solve_kkt_one_sided`, `solve_kkt_huang`.
* Linear systems with a random right-hand side: law of the solution for any ABS method (`stochastic.hpp`).
* Nonlinear equations from poor starting points (`solve_nonlinear_robust`): damping, automatic order of the
  equations, fallback step (`docs/NONLINEAR_ROBUST.md`).
* Discretized nonlinear ABS methods, without derivatives (`solve_difference_abs`).
* The 14 MINPACK test systems (`nonlinear_hard_problems.hpp`). New value `NonlinearStop::LocalMinimum`.

**Known limits**

* The C interface is still for double precision and dense matrices only. The sparse, iterative and nonlinear methods are
  available from C++ only.
* A matrix of full rank with a condition number above about 1e12 may be declared rank deficient, as in 2.0.0: pass a
  smaller `dep_tol` for it. `absp_dlstsq_refined` supposes full rank and works up to about 1e14.
* Streams and `absp_dstochastic` take the equations in the order given, so rare errors on the rank remain (about 1 random
  matrix of deficient rank out of 500 for n = 200).
* Editable streams store 3 n^2 numbers.

## 2.0.0

First release. The number 2 marks a new library: ABSPACK was the name of the Fortran codes of the ABS group
in Bergamo, from which no code is taken.

**`abspack`, compiled library with a stable C interface** (`docs/C_API.md`)

* 15 functions: linear systems of any shape and rank (basic or minimum-norm solution), least squares, rank and
  null space, quadratic programming with equality constraints, linear programming, equations arriving one at
  a time.
* Matrix products by an external BLAS, or built in. Shared or static library, CMake package and pkg-config file.
* Tested on Linux, macOS and Windows.

**Python package `abspack`** (folder `python/`)

* All the functions of the C interface on NumPy arrays, with exceptions in place of status codes.

**`absla`, header-only C++17 library**

* Linear systems: the general scaled ABS class with free parameters; implicit LU and LX (plain, blocked,
  sparse), Huang and modified Huang (plain, block, limited memory), implicit QR, optimally stable methods, two
  equations per step, optimally conditioned scaling vectors.
* Changing problems: equations added, removed or changed by a rank-one term.
* Least squares: the six algorithms of Spedicato and Bodon (1993), minimum-norm solutions, pseudoinverse.
* Iterative forms: ABS versions of CG, GMRES, LSQR and Craig, next to the textbook ones.
* Optimisation: KKT systems (dense and sparse), convex quadratic programming, feasible-direction methods,
  linear programming by interior points, linear inequalities.
* Nonlinear equations (one-step, multistep and quasi-Newton) and nonlinear least squares.
* Integer systems: all the integer solutions, Hermite normal form, WZ, ZW and octant factorizations, exact.

**Known limits**

* Double precision and dense matrices only in the C interface. The methods for inequalities, quadratic
  programming with inequalities, rank-one changes and integer systems are available from C++ only.
* The rank depends on a tolerance. By default the compiled library counts an equation as dependent when less than
  1e-11 of it is new. A matrix of full rank with a condition number above about 1e12 may therefore be declared rank
  deficient: pass a smaller `dep_tol` for it.
* In the C++ headers `absla::auto_tol` suits matrices of full rank only: on rank-deficient ones it often finds too
  large a rank. The fixed default, 1e-10, does not have this defect in our tests.
* On most problems solved once the standard solvers are faster: see the summary at the top of `README.md`.

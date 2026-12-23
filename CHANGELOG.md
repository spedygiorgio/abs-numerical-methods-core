# Changes

The version number is that of the C interface (`cpp/include/abspack.h`). What stays the same between two
versions 2.x is stated in `docs/C_API.md`. The promise covers the C interface only: the C++ headers
`absla/*.hpp` may still change.

## 2.1.0 (not released yet)

Everything that existed in 2.0.0 is unchanged: programs compiled with it run with this version.

**C interface**, 12 new functions

* `absp_dqp`: convex quadratic programming with equations and inequalities.
* `absp_dfeasible`: a point that satisfies equations and inequalities, or a proof that none exists.
* Streams of the new kind `ABSP_STREAM_EDITABLE`: `absp_dstream_remove`, `absp_dstream_rank_one` and
  `absp_dstream_set_rhs` remove an equation, change the matrix by a rank-one term and replace the right-hand sides.
* `absp_isolve`, `absp_ihermite`: integer solutions and Hermite normal form, exact. The results are objects of the new
  type `absp_integers`, which holds numbers of any size.
* `absp_dstochastic`: mean and covariance of the solution of a system with a random right-hand side.
* New status codes 4, 5 and 6.

**Python package**

* Moved to its own repository, [abs-numerical-methods-python](https://github.com/spedygiorgio/abs-numerical-methods-python),
  with its own changelog.

**`absla`, header-only C++17 library**

* Linear systems with a random right-hand side: law of the solution for any ABS method (`stochastic.hpp`).
* Nonlinear equations from poor starting points (`solve_nonlinear_robust`): damping, automatic order of the
  equations, fallback step (`docs/NONLINEAR_ROBUST.md`).
* Discretized nonlinear ABS methods, without derivatives (`solve_difference_abs`).
* The 14 MINPACK test systems (`nonlinear_hard_problems.hpp`). New value `NonlinearStop::LocalMinimum`.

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

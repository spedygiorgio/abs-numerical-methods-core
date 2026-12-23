# Changes

The version number is that of the C interface (`cpp/include/abspack.h`). What stays the same between two
versions 2.x is stated in `docs/C_API.md`. The promise covers the C interface only: the C++ headers
`absla/*.hpp` may still change.

## 2.0.0

First release. The number 2 marks a new library: ABSPACK was the name of the Fortran codes of the ABS group
in Bergamo, from which no code is taken.

**`abspack`, compiled library with a stable C interface** (`docs/C_API.md`)

* 15 functions: linear systems of any shape and rank (basic or minimum-norm solution), least squares, rank and
  null space, quadratic programming with equality constraints, linear programming, equations arriving one at
  a time.
* Matrix products by an external BLAS, or built in. Shared or static library, CMake package and pkg-config file.
* Tested on Linux, macOS and Windows.

**`absla`, header-only C++17 library**

* Linear systems: the general scaled ABS class with free parameters; implicit LU and LX (plain, blocked,
  sparse), Huang and modified Huang (plain, block, limited memory), implicit QR, optimally stable methods, two
  equations per step.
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
* On most problems solved once the standard solvers are faster: see the summary at the top of `README.md`.

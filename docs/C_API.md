# The compiled library and its C interface

`abspack` is the compiled form of the ABS methods: one library, called through the plain C header
[`cpp/include/abspack.h`](../cpp/include/abspack.h), from which bindings for Python, R, Julia or Fortran can
be made. The header is the reference: it documents every argument. This page explains the choices.

```
 Python      R      Julia, Fortran, C          C++
      \      |      /                           |
     abspack.h  (stable C interface)            |
             |                                  |
     compiled library, matrix products by BLAS  |
             |                                  |
             +----- absla/*.hpp (header-only core, all the methods)
```

## Functions

| Function | Problem | Method |
|---|---|---|
| `absp_dsolve` | `A X = B`, any shape and rank, a basic solution | implicit LX, blocked |
| `absp_dminnorm` | `A X = B`, the solution of minimum norm | modified Huang, blocked |
| `absp_dlstsq` | least squares, any shape and rank, minimum norm | Gram-Schmidt form (Spedicato-Bodon 1993, Algorithm 5), blocked |
| `absp_dlstsq_refined` (2.1) | the same for full rank, correct to about 15 digits | as above, plus iterative refinement; see `ITERATIVE_REFINEMENT.md` |
| `absp_dnullspace` | rank and null space | implicit LX, blocked |
| `absp_ssolve`, `absp_csolve`, `absp_zsolve`, and the same for `minnorm`, `lstsq`, `nullspace` (2.2) | the four problems above in single precision, single complex and double complex | the same |
| `absp_dkkt` | quadratic programming with equality constraints | ABS null-space method |
| `absp_dlp` | linear programming | interior point method with Huang's factors |
| `absp_dqp` (2.1) | convex quadratic programming with equations and inequalities | dual active set on Xia's form |
| `absp_dqp_create`, `_next`, `_free` (2.3) | quadratic programs in sequence: same matrices, other right-hand sides | as `absp_dqp`, from the active constraints of the program before; see `QP_SOLVERS.md` |
| `absp_dstochastic` (2.1) | mean and covariance of the solution of `A x = b` with random `b` | Huang, or weighted Huang for conditioning; see `STOCHASTIC.md` |
| `absp_dfeasible` (2.1) | a point with `A x = b`, `C x <= d`, or a proof that none exists | implicit LX, then active set |
| `absp_dstream_*` | equations arriving one at a time | implicit LX or Huang, one step per equation |
| `absp_dstream_remove`, `_rank_one`, `_set_rhs` (2.1) | equations removed, `A` changed to `A + u v'`, new right-hand sides | exchange steps on the implicit LX |
| `absp_isolve` (2.1) | all the integer solutions of `A x = b` | integer ABS method, exact |
| `absp_ihermite` (2.1) | Hermite normal form | integer ABS method, exact |
| `absp_iinequalities` (2.2) | all the integer solutions of `A x <= b`, m <= n | integer ABS method, exact; see `INTEGER_ABS.md` |
| `absp_ilp` (2.2) | minimise `c'x` with `A x <= b`, x integer, m <= n | integer ABS method, then search or shortest path in a group, exact |
| `absp_integers_*` (2.1) | reading results made of integers of any size | |
| `absp_dsparse_solve` (2.2) | `A x = b`, sparse `A` of any shape and rank | implicit LX on sparse rows |
| `absp_dbanded_solve` (2.3) | `A x = b`, band matrix of any shape and rank, also with full rows and columns at the end | implicit LX, moving window; see `BANDED.md` |
| `absp_dbanded_rows` (2.3) | the same, with the rows supplied one at a time and not stored | the same |
| `absp_dsparse_lstsq`, `absp_dsparse_minnorm` (2.3) | least squares and minimum norm for band and staircase matrices | Householder reflections; see `BANDED.md` |
| `absp_dsparse_krylov` (2.2) | sparse `A x = b`, least squares, minimum norm | CG, GMRES, LSQR, Craig and their ABS forms; Fridman and BiCG (2.3), see `CONJUGATE_TYPE.md`; ABS-Craig improved in 2.3, see `REPROJECTION.md` |
| `absp_dkrylov` (2.2) | the same, with `A` known only through its products | the same |
| `absp_dsparse_kkt` (2.2) | sparse quadratic programming with few equality constraints | conjugate gradients projected by Huang, preconditioned by an incomplete Cholesky factorization of `G` |
| `absp_dnonlinear` (2.2) | `F(x) = 0` | nonlinear implicit LU (Brown), Huang (Brent), quasi-Newton ABS, Newton; see `NONLINEAR_ROBUST.md` |
| `absp_dnonlinear_lstsq` (2.2) | minimise `||f(x)||^2` | orthogonally scaled ABS, Levenberg-Marquardt; see `NONLINEAR_LEAST_SQUARES.md` |
| `absp_dminimize` (2.2) | minimise a smooth `f(x)` with `A x = b`, `C x <= d` | active set, quasi-Newton on Xia's Abaffian; see `XIA_FEASIBLE_DIRECTIONS.md` |
| `absp_dsparse_secant` (2.2) | sparse symmetric `B` with `B d = y` (quasi-Newton update) | explicit ABS formula, or least change; see `SPARSE_SECANT.md` |
| `absp_dsparse_minimize` (2.2) | minimise a smooth `f(x)` of many unknowns with a sparse Hessian | trust region with the updates above, or differences of gradients |
| `absp_version`, `absp_blas`, `absp_status_string`, `absp_last_error` | information | |

Those marked 2.1 exist from version 2.1.0, `absp_version() >= 20100`, those marked 2.2 from 2.2.0, `>= 20200`, and those marked 2.3 from 2.3.0, `>= 20300`.
Some methods are available only from C++, through `absla/absla.hpp`: among them the multistep and the discretized nonlinear
methods, the explicit solution of inequalities, and the WZ and ZW factorizations. They can be added later without disturbing what is there.

## Example

```c
#include <abspack.h>

double A[] = {2, 1, 1, -1};      /* the matrix [2 1; 1 -1], by COLUMNS */
double b[] = {5, 1}, x[2];
absp_int rank;
int status = absp_dsolve(2, 2, 1, A, 2, b, 2, -1, -1, x, 2, &rank);
if (status != 0) puts(absp_last_error());
```

From Python use the package
[abs-numerical-methods-python](https://github.com/spedygiorgio/abs-numerical-methods-python). Its module `_capi.py` is also an example of a
binding: it declares the functions with `ctypes` and translates the status codes into exceptions.

The Rust package is in [`rust/`](../rust/README.md). It compiles the library by itself and translates the status codes into values of type `Error`.

### Constraints: `absp_dqp` and `absp_dfeasible`

Both have the constraints in the form `A x = b`, `C x <= d`. For `a'x >= beta` give the row `-a` and `-beta`. As in
`absp_dkkt` the function minimised is `1/2 x'G x - g'x`, **with the minus sign**, and the multipliers satisfy
`G x + A'y + C'z = g`, with `z >= 0`.

When there is no solution `absp_dfeasible` returns `ABSP_INCOMPATIBLE` and two vectors with `A'y + C'z = 0`, `z >= 0`,
`b'y + d'z = -1`. They prove the answer, and two matrix products are enough to check it. `absp_dqp` gives no such proof,
but with `G = I`, `g = x0` it returns the feasible point *nearest* to `x0`, in a time of the same order.

### Streams that can be changed

A stream of the kind `ABSP_STREAM_EDITABLE` accepts three more operations, each of the order of `n * rank`
operations instead of a new solution from scratch:

```c
absp_dstream *s;
double e2[] = {0, 1}, v[] = {1, 0}, x[2];
absp_dstream_create(ABSP_STREAM_EDITABLE, 2, -1, -1, &s);
/* ... two calls of absp_dstream_add ... */
absp_dstream_rank_one(s, e2, v, NULL);      /* adds v to the second equation: A <- A + e2 v' */
absp_dstream_remove(s, 0);                  /* the second equation is now number 0 */
absp_dstream_solution(s, x, NULL);
```

Only the equations accepted as new are held and numbered. A redundant one is forgotten: if it can become
independent later, because another one is removed or changed, the caller must add it again.

### A general function with linear constraints

`absp_dminimize` minimises any smooth function under the constraints of `absp_dqp`. The gradient is optional:

```c
int f(const double *x, double *value, double *gradient, void *data) {   /* entropy; not defined for x_j <= 0 */
    int j;
    for (*value = 0, j = 0; j < 3; ++j) *value += x[j] > 0 ? x[j] * log(x[j]) : NAN;
    return 0;                                                           /* gradient is NULL: derivatives = 0 */
}
double A[] = {1, 1, 1}, one = 1, x[] = {0.2, 0.3, 0.5};                 /* x_0 + x_1 + x_2 = 1;  the result is 1/3, 1/3, 1/3 */
absp_dminimize(3, 1, 0, f, 0, NULL, A, 1, &one, NULL, 1, NULL, x, 0, 0, x, NULL, NULL, NULL, NULL, NULL);
```

### All the solutions of `A x <= b`

If `A` is m x n with independent rows (so m <= n) every solution of `A x <= b` is `x = R (b - s) + Z q`, with any `s >= 0` and any `q`
(Esmaeili, Mahdavi-Amiri and Spedicato 2004). `s` is the vector of the slacks `b - A x`. There is no special function, because two calls give `R` and `Z`:

* `R`, a right inverse of `A`: `absp_dminnorm` (or `absp_dsolve`) with the identity matrix of order m as right-hand side;
* `Z`, a basis of the null space: `absp_dnullspace`.

### Integers of any size

`absp_isolve` and `absp_ihermite` take 64-bit integers, but their results may be larger, even for small data: the last
entry of a Hermite form is often a determinant. So the results are opaque objects:

```c
int64_t A[] = {6, 10}, b[] = {4}, x[2];           /* 6 x + 10 y = 4 */
absp_integers *X, *N;
if (absp_isolve(1, 2, A, 1, b, ABSP_REDUCE_EACH_STEP, &X, &N, NULL, NULL) == ABSP_OK) {
    int status = absp_integers_get(X, x, 2);      /* ABSP_TOO_LARGE if a number needs more than 64 bits */
    absp_integers_free(X), absp_integers_free(N);
}
```

`absp_integers_text` gives any entry, however large, in decimal digits: Python, R (package `gmp`) and Julia read
them directly.

### Single precision and complex numbers

`absp_dsolve`, `absp_dminnorm`, `absp_dlstsq` and `absp_dnullspace` have three sisters each, with the letters of LAPACK: `s`, `c`, `z`.
A complex number is a pair (real part, imaginary part), the layout of every common language, so a cast of the pointer is enough;
the dimensions count complex numbers:

```c
double A[] = {1,1,  1,0,  1,0,  0,-1};      /* [1+i 1; 1 -i], by columns */
double b[] = {2,1,  1,0}, x[4];             /* x = (x[0] + i x[1], x[2] + i x[3]) */
absp_zsolve(2, 2, 1, A, 2, b, 2, -1, -1, x, 2, NULL);
```

Norms and orthogonality use the conjugate, `A Z = 0` does not. In single precision the default tolerances are larger (see `abspack.h`):
a matrix with a condition number above about 1e4 may be declared rank deficient. Single precision takes half the memory and from 50% to 100%
of the time.

### Sparse matrices

A sparse matrix is given by rows (CSR), counting from 0, because the ABS methods take one equation at a time:

```c
absp_int row_ptr[] = {0, 2, 3}, col[] = {0, 2, 1};       /* [4 0 1; 0 3 0] */
double val[] = {4, 1, 3}, b[] = {5, 6}, x[3];
absp_dsparse_solve(2, 3, row_ptr, col, val, b, ABSP_PIVOT_SPARSE, -1, -1, x, NULL, NULL);
```

R (package Matrix) and Julia store the columns: the three arrays of the transposed matrix are the ones wanted here.

`absp_dsparse_solve` checks its solution in all the equations. `absp_dsparse_krylov` computes the residual again from `x`
before saying that it has converged. Neither returns 0 with a solution that does not satisfy the tolerance (for the iterative
methods, 10 times the tolerance).

### Functions of the caller

`absp_dkrylov`, `absp_dbanded_rows`, `absp_dnonlinear`, `absp_dnonlinear_lstsq`, `absp_dminimize` and `absp_dsparse_minimize` call functions of the program that uses them. Each returns 0 to go on and
another number to stop, and receives an address `data` that the library does not touch:

```c
int circle(absp_int i, const double *x, double *out, void *data) {     /* x^2 + y^2 = 4,  x y = 1 */
    *out = i == 0 ? x[0]*x[0] + x[1]*x[1] - 4 : x[0]*x[1] - 1;
    return 0;
}
double x[] = {2, 0};
absp_dnonlinear(ABSP_NL_IMPLICIT_LU, 2, 0, circle, NULL, NULL, x, 1, 0, 0, x, NULL, NULL, NULL);
```

An exception of the calling language must not cross the library. The binding catches it, returns 1, and raises it again when the
library has returned `ABSP_STOPPED`: so do the Python package and, with `R_UnwindProtect`, the R one.

## Conventions

* **Matrices by columns**, with a leading dimension, as in LAPACK. R, Julia and Fortran arrays can be passed as
  they are; NumPy arrays must be in Fortran order.
* **Inputs are never modified**, unlike in LAPACK, so a binding needs no defensive copies.
* **Status codes.** `0` success; `-i` the i-th argument is invalid, as LAPACK's `INFO`; positive values describe
  the problem (`1` incompatible, `2` singular, `3` not converged, `4` not positive definite, `5` no integer
  solution, `6` too large for 64 bits, `7` stopped by a function of the caller, `8` objective without a minimum, `9` dependent rows); `-1000` no memory, `-1001` internal error.
  NaN and infinity in the input are reported as invalid arguments. `absp_last_error()` adds a sentence.
* **Rank.** An underdetermined or rank-deficient system is not an error for an ABS method: the functions
  return `0` and the rank. A caller that expects a nonsingular matrix must compare the rank with `n`.
* **Tolerances.** A negative value selects the default: `1e-11` for dependence (`1e-10` in the functions
  that must take the equations in the order given: streams, `absp_dstochastic`, `absp_dqp`, `absp_dfeasible`, `absp_dsparse_*`),
  `1e-8` for compatibility. With the default, `absp_dsolve` and `absp_dnullspace` also recognise equations that look
  dependent only because of the units of the unknowns (`docs/ROBUSTNESS.md`, section 2).
* **64-bit integers** (`absp_int`) on every platform. The BLAS must have the usual 32-bit integers.
* **No struct crosses the interface**, only numbers, arrays and two kinds of opaque handle.

## What "stable" means

From the release of 2.0.0 (git tag) on, for every version 2.x:

1. no function is removed, no argument or meaning is changed, no status code or constant gets another value;
2. new functions and new positive status codes may be added;
3. a program compiled against 2.x runs with every later 2.y library (`SOVERSION 2`, `libabspack.so.2`);
4. an incompatible change requires version 3.

The values of the default tolerances are not part of the promise: they may be improved in a later 2.y, and the
changelog will say so. A program that needs a fixed value must pass it instead of a negative number.

Nothing was promised before that tag. The list of exported functions is kept in
`cpp/abi/abspack-2.symbols` and the test `abi_symbols` fails if the library differs from it.

## Building

```
cmake -S cpp -B build
cmake --build build --config Release
ctest --test-dir build -C Release
cmake --install build --config Release --prefix <folder>
```

| Option | Default | Meaning |
|---|---|---|
| `ABSPACK_BLAS` | `AUTO` | `ON`: a BLAS is required; `OFF`: built-in matrix product; `AUTO`: a BLAS if there is one |
| `BLA_VENDOR`, `BLAS_LIBRARIES` | | which BLAS, see CMake's `FindBLAS` |
| `BUILD_SHARED_LIBS` | `ON` | shared or static library |
| `ABSPACK_BUILD_TESTS`, `ABSPACK_BUILD_EXAMPLES` | `ON` | |

Then, in another CMake project: `find_package(abspack 2 REQUIRED)` and
`target_link_libraries(program abspack::abspack)`; with other tools, `pkg-config --cflags --libs abspack`.
`.github/workflows/library.yml` and `library-macos.yml` do all this on Linux (OpenBLAS), macOS (Accelerate) and Windows (OpenBLAS and
built-in) at every change of `cpp/`.

## Speed and accuracy

`benchmark_abspack` on a 4-core cloud machine, random matrices, seconds. The first three columns are square
n x n systems, the last two are 2n x n least squares:

| n, threads | `absp_dsolve` | `absp_dminnorm` | LAPACK `dgesv` | `absp_dlstsq` | LAPACK `dgels` |
|---|---|---|---|---|---|
| 1000, 1 thread | 0.032 | 0.11 | 0.024 | 0.14 | 0.11 |
| 2000, 1 thread | 0.21 | 0.80 | 0.14 | 1.1 | 0.87 |
| 1000, 4 threads | 0.028 | 0.056 | 0.025 | 0.071 | 0.060 |
| 2000, 4 threads | 0.13 | 0.32 | 0.15 | 0.47 | 0.38 |
| 1000, 1 thread, built-in product | 0.076 | 0.32 | | 0.54 | |

Before 2.2.0, on the same machine, `absp_dlstsq` took 0.27 and 2.1 s on one thread, 0.12 and 0.82 s on four.

Relative error of the solution, n = 200 (least squares 400 x 200):

| cond(A) | `absp_dsolve` | `absp_dminnorm` | `dgesv` | `absp_dlstsq` | `dgels` |
|---|---|---|---|---|---|
| 1e2 | 3.5e-15 | 3.2e-15 | 5.1e-15 | 2.0e-15 | 1.7e-15 |
| 1e6 | 7.9e-12 | 1.0e-11 | 6.4e-12 | 4.4e-12 | 3.3e-12 |
| 1e10 | 3.3e-08 | 4.8e-08 | 2.0e-08 | 2.9e-08 | 2.5e-08 |
| 1e13 | 6.6e-05 | 3.7e-05 | 4.5e-05 | 1.7e-05 | 3.1e-05 |

The last row needs `dep_tol = 1e-14`. With the default, `1e-11`, a matrix with a condition number above about 1e12
may be declared rank deficient: at 1e13 the rank found is 195 of 200 and the solution differs from the exact one by
4 to 10%. The default is chosen for the opposite case, equations that are really dependent. There a tolerance close
to the machine precision takes rounding noise for new equations, and the "solution" is of the order of 1e14
(`10 eps sqrt(n)`, used until December 2026, did so on 30 random 300 x 300 matrices of rank 200 out of 30).
Since 2.1.0 the equations whose new part is small are examined last, which makes the rank reliable (`docs/ROBUSTNESS.md`).

With BLAS the implicit LX is about 1.5 times slower than LAPACK's LU on one thread and equivalent on four; least
squares with twice as many equations as unknowns is 1.2 to 1.3 times slower than Householder QR, up to 2.2 times when the matrix is square,
and faster up to about 200 unknowns. The accuracy is the same.

The four types of number, `benchmark_number_types`, one thread, n = 1000 (least squares 2000 x 1000), seconds, best of three:

| type | `solve` | `minnorm` | LAPACK `?gesv` | `lstsq` | LAPACK `?gels` |
|---|---|---|---|---|---|
| single | 0.016 | 0.058 | 0.011 | 0.079 | 0.058 |
| double | 0.030 | 0.090 | 0.022 | 0.129 | 0.105 |
| single complex | 0.071 | 0.167 | 0.033 | 0.233 | 0.166 |
| double complex | 0.087 | 0.294 | 0.049 | 0.431 | 0.296 |

The errors are as large as those of LAPACK in the same type.

On 151 matrices of the Harwell-Boeing collection (`docs/MEASUREMENTS.md`, measured with 2.1.0) `absp_dsolve` is as accurate as `dgesvx`, the LAPACK driver
that rescales the matrix, and at least 10 times more accurate than `dgesv` on 33 of the 126 nonsingular ones, those with badly scaled rows. There it
takes 1.3 to 3.4 times the time of `dgesv` (median 1.6): when many equations have a small new part, examining them again costs time.

`absp_dlstsq_refined` takes 25 to 40% more time than `absp_dlstsq` (n = 500 and 1000, one thread) and removes the growth of the
error with cond(A): on an integer problem with condition number 1.5e10 the error goes from 5e-7 to zero. The result is exact
for the numbers stored in `A` and `B`, which does not help when the data themselves have few correct digits.

The functions that take one constraint or one equation at a time, and `absp_dlp`, use the BLAS since 2.2.0. Milliseconds before and after,
OpenBLAS on one thread, `benchmark_blas_level2` (n unknowns; n/2 equations, or 2n inequalities for `absp_dqp` and `absp_dfeasible`):

| n | `absp_dlp` | `absp_dqp` | `absp_dfeasible` | `absp_dstochastic` | stream, basic | stream, minimum norm | stream, editable |
|---|---|---|---|---|---|---|---|
| 10 | 0.012, 0.012 | 0.008, 0.008 | 0.008, 0.007 | 0.006, 0.006 | 0.001, 0.001 | 0.001, 0.001 | 0.001, 0.001 |
| 30 | 0.107, 0.102 | 0.13, 0.11 | 0.12, 0.07 | 0.063, 0.052 | 0.004, 0.005 | 0.007, 0.005 | 0.005, 0.006 |
| 100 | 2.6, 1.6 | 4.6, 2.7 | 6.4, 2.6 | 2.0, 0.83 | 0.080, 0.069 | 0.20, 0.07 | 0.11, 0.10 |
| 400 | 245, 74 | 297, 180 | 437, 184 | 136, 51 | 4.8, 2.6 | 13, 4.5 | 6.6, 4.0 |
| 800 | 2206, 496 | 3816, 2448 | 5270, 2811 | 1317, 891 | 41, 21 | 108, 56 | 71, 44 |

On four threads, n = 800: `absp_dlp` 341, `absp_dqp` 1837, `absp_dfeasible` 1459, `absp_dstochastic` 565. Without an external BLAS the
gain is smaller, from nothing to 2 times (for example `absp_dlp` 2219 to 1049 and `absp_dqp` 3861 to 3549).

## Known limits

* Single precision and complex numbers only for linear systems, least squares and null spaces, without `lstsq_refined`.
* `absp_dsparse_solve` is not a competitor of sparse LU for large square systems (20 to 140 times slower than UMFPACK in our
  tests). It is meant for rectangular or rank-deficient ones of moderate size.
* `absp_dqp`, `absp_dfeasible`, `absp_dstochastic` and the streams take one constraint or equation at a time, so they use matrix-vector operations of
  the BLAS, not matrix products: for large problems the limit is the speed of the memory. The factorisation inside `absp_dlp` uses products.
* The least-squares and minimum-norm functions examine columns (or equations) in the given order, without
  pivoting. On matrices whose rank is not clear-cut an SVD is a safer judge.

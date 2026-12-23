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
| `absp_dnullspace` | rank and null space | implicit LX, blocked |
| `absp_dkkt` | quadratic programming with equality constraints | ABS null-space method |
| `absp_dlp` | linear programming | interior point method with Huang's factors |
| `absp_dstream_*` | equations arriving one at a time | implicit LX or Huang, one step per equation |
| `absp_version`, `absp_blas`, `absp_status_string`, `absp_last_error` | information | |

The other methods (Krylov, sparse, nonlinear, ...) are available from C++ through `absla/absla.hpp` and can be
added to the C interface later without disturbing what is there.

## Example

```c
#include <abspack.h>

double A[] = {2, 1, 1, -1};      /* the matrix [2 1; 1 -1], by COLUMNS */
double b[] = {5, 1}, x[2];
absp_int rank;
int status = absp_dsolve(2, 2, 1, A, 2, b, 2, -1, -1, x, 2, &rank);
if (status != 0) puts(absp_last_error());
```

From Python use the package in [`python/`](../python/README.md). Its module `_capi.py` is also an example of a
binding: it declares the functions with `ctypes` and translates the status codes into exceptions.

## Conventions

* **Matrices by columns**, with a leading dimension, as in LAPACK. R, Julia and Fortran arrays can be passed as
  they are; NumPy arrays must be in Fortran order.
* **Inputs are never modified**, unlike in LAPACK, so a binding needs no defensive copies.
* **Status codes.** `0` success; `-i` the i-th argument is invalid, as LAPACK's `INFO`; positive values describe
  the problem (`1` incompatible, `2` singular, `3` not converged); `-1000` no memory, `-1001` internal error.
  NaN and infinity in the input are reported as invalid arguments. `absp_last_error()` adds a sentence.
* **Rank.** An underdetermined or rank-deficient system is not an error for an ABS method: the functions
  return `0` and the rank. A caller that expects a nonsingular matrix must compare the rank with `n`.
* **Tolerances.** A negative value selects the default: `1e-11` for dependence, `1e-8` for compatibility.
* **64-bit integers** (`absp_int`) on every platform. The BLAS must have the usual 32-bit integers.
* **No struct crosses the interface**, only numbers, arrays and one opaque handle.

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
`.github/workflows/library.yml` does all this on Linux (OpenBLAS), macOS (Accelerate) and Windows (OpenBLAS and
built-in) at every change of `cpp/`.

## Speed and accuracy

`benchmark_abspack` on a 4-core cloud machine, random matrices, seconds. The first three columns are square
n x n systems, the last two are 2n x n least squares:

| n, threads | `absp_dsolve` | `absp_dminnorm` | LAPACK `dgesv` | `absp_dlstsq` | LAPACK `dgels` |
|---|---|---|---|---|---|
| 1000, 1 thread | 0.054 | 0.22 | 0.036 | 0.42 | 0.18 |
| 2000, 1 thread | 0.22 | 1.13 | 0.14 | 2.6 | 1.1 |
| 1000, 4 threads | 0.040 | 0.12 | 0.035 | 0.18 | 0.085 |
| 2000, 4 threads | 0.17 | 0.59 | 0.16 | 0.99 | 0.52 |
| 1000, 1 thread, built-in product | 0.076 | 0.46 | | 0.98 | |

Relative error of the solution, n = 200 (least squares 400 x 200):

| cond(A) | `absp_dsolve` | `absp_dminnorm` | `dgesv` | `absp_dlstsq` | `dgels` |
|---|---|---|---|---|---|
| 1e2 | 3.5e-15 | 4.1e-15 | 3.1e-15 | 2.1e-15 | 1.6e-15 |
| 1e6 | 9.9e-12 | 1.1e-11 | 7.5e-12 | 8.6e-12 | 4.0e-12 |
| 1e10 | 4.1e-08 | 6.1e-08 | 2.8e-08 | 2.7e-08 | 2.8e-08 |
| 1e13 | 6.6e-05 | 3.7e-05 | 4.5e-05 | 1.7e-05 | 3.1e-05 |

The last row needs `dep_tol = 1e-14`. With the default, `1e-11`, a matrix with a condition number above about 1e12
may be declared rank deficient: at 1e13 the rank found is 195 of 200 and the solution differs from the exact one by
4 to 10%. The default is chosen for the opposite case, equations that are really dependent. There a tolerance close
to the machine precision takes rounding noise for new equations, and the "solution" is of the order of 1e14
(`10 eps sqrt(n)`, used until December 2026, did so on 30 random 300 x 300 matrices of rank 200 out of 30).

With BLAS the implicit LX is about 1.5 times slower than LAPACK's LU on one thread and equivalent on four; least
squares is 2 to 2.5 times slower than Householder QR. The accuracy is the same.

## Known limits

* Only double precision, dense matrices. The letter `d` in the names leaves room for `s`, `c`, `z`.
* `absp_dlp` and the streams use the plain loops of the header-only core, not the BLAS.
* The least-squares and minimum-norm functions examine columns (or equations) in the given order, without
  pivoting. On matrices whose rank is not clear-cut an SVD is a safer judge.

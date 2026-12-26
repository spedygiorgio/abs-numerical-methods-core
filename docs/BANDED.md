# Band matrices

What the library does with matrices whose nonzeros lie near the diagonal, and how it compares. Three headers:

| Problem | C++ | C | Method |
|---|---|---|---|
| `A x = b`, band or tridiagonal | `solve_banded`, `solve_tridiagonal` | `absp_dbanded_solve` | implicit LX, moving window |
| the same with some full rows and columns at the end | `solve_bordered` | `absp_dbanded_solve` | the same |
| the same, rows supplied one at a time | `solve_banded_rows` | `absp_dbanded_rows` | the same |
| least squares, minimum norm | `least_squares_banded`, `minimum_norm_banded` | `absp_dsparse_lstsq`, `absp_dsparse_minnorm` | Householder reflections |

All accept any shape and rank. The starting point for the last three rows is J. Abaffy, *ABS algorithms for sparse linear systems* (NATO ASI F77,
Springer 1991, pp. 111-131), called AB91 below. The derivations are in `banded.hpp` and `banded_qr.hpp`; plain bands against `dgbsv` are in the
README.

All the times are in milliseconds, on one thread of a Xeon at 2.1 GHz, OpenBLAS, the best of 3 runs.

## Full rows and columns at the end

Periodic problems, a constraint on the sum of the unknowns, a few parameters common to all the equations: a band `B` bordered by `p` full
columns and rows. The full columns stay in the window, and for the full rows the products `H c` are updated at each step. The
usual way is a band LU factorisation of `B` and a Schur complement of order `p`.

| B | n, diagonals per side, p | ABS | `dgbsv` + Schur | KLU | error ABS | error Schur |
|---|---|---|---|---|---|---|
| dominant | 100,000, 1, 1 | 15 | 11 | 58 | 4e-14 | 6e-14 |
| dominant | 50,000, 2, 10 | 29 | 23 | 161 | 1e-12 | 2e-12 |
| dominant | 10,000, 20, 5 | 12 | 9 | 54 | 2e-13 | 2e-13 |
| random | 100,000, 1, 1 | 13 | 14 | | 1.2e-10 | 1.1e-9 |
| random | 50,000, 2, 10 | 34 | 23 | | 3e-11 | 5e-9 |
| random | 10,000, 20, 5 | 16 | 11 | | 1e-12 | 5e-12 |
| singular | 100,000, 1, 1 | 13 | fails | | 1.4e-13 | |

* The Schur complement is up to 1.5 times faster. It loses digits when `B` is ill-conditioned (4 to 160 times here), and fails when `B` is
  singular although `A` is not. ABS does not need `B` to be regular: a full column becomes the pivot.
* General sparse solvers are slower on these matrices. KLU fills the whole matrix if a pivot falls in the full row (25 million elements for
  n = 8000), so it is given only for "dominant"; the analysis of UMFPACK takes 3.7 s for n = 100,000.

Full output: `docs/results/benchmark_bordered.txt`.

## Full below the diagonal, few diagonals above

Differential equations with an integral over the past have such matrices. `L` is never formed by ABS, so the rows can be computed when they are
needed and forgotten: for `n` = 4000 the method uses 0.4 MB where the matrix has 64. (AB91, theorem 3.1.)

| Matrix, n, diagonals above | elements only | ABS, elements included | `dgesv` | `dgbtrf` on the transposed | memory ABS | memory LAPACK |
|---|---|---|---|---|---|---|
| integral equation, 4000, 1 | 93 | 178 | 1107 | 109 | 0.4 MB | 128 MB |
| random, 4000, 1 | 18 | 105 | 861 | 97 | 0.4 MB | 128 MB |
| random, 4000, 5 | 19 | 162 | 878 | 73 | 0.6 MB | 128 MB |
| random, 4000, 20 | 21 | 269 | 1189 | 203 | 1.6 MB | 128 MB |

The time is about that of the best use of LAPACK, a band factorisation of the transposed matrix, up to 2.2 times more. The gain is the
memory, which is proportional to `n` and not to `n^2`. The error is 7 to 70 times that of `dgbtrf`, and 1 to 3 times that of `dgesv`.

## Least squares and minimum norm

AB91 also gives the band forms of implicit QR and of Huang's method. As they are, they are not good enough: in the window implicit QR is a
factorisation of the normal equations, and Huang's method cannot repeat the orthogonalisation. `banded_qr.hpp` therefore computes the same
triangular factor with Householder reflections, by blocks of rows. This is the sequential QR factorisation of Lawson and Hanson (1974); for
the minimum norm it is Huang's method with `H` kept as a product of reflections.

| Problem, rows x columns, w = elements per row or column | `banded_qr.hpp` | SuiteSparseQR | normal equations, `dpbsv` | Huang in the window |
|---|---|---|---|---|
| least squares, 100,000 x 50,000, 4 | 17 | 35 | 5 | |
| least squares, 100,000 x 50,000, 10 | 26 | 56 | 12 | |
| least squares, 20,000 x 10,000, 40 | 16 | 33 | 10 | |
| minimum norm, 50,000 x 100,000, 4 | 23 | 44 | 5 | 9 |
| minimum norm, 50,000 x 100,000, 10 | 45 | 78 | 14 | 47 |
| minimum norm, 10,000 x 20,000, 40 | 25 | 43 | 10 | 122 |

Relative error of `x` when `A` is ill-conditioned (pairs of almost equal rows, or columns, that differ by `delta`):

| Problem | delta | `banded_qr.hpp` | SuiteSparseQR | normal equations | Huang in the window |
|---|---|---|---|---|---|
| least squares | 1e-4 | 4e-10 | 5e-10 | 1e-6 | |
| least squares | 1e-6 | 3e-6 | 3e-6 | 8e-3 | |
| least squares | 1e-8 | 4e-2 | 6e-2 | fails | |
| minimum norm | 1e-4 | 9e-12 | 2e-11 | 1e-11 | 8e-12 |
| minimum norm | 1e-6 | 1e-9 | 1e-9 | 1e-9 | 9e-10 |
| minimum norm | 1e-8 | 1e-7 | 1e-7 | fails | 1e-5 |

* Same accuracy as SuiteSparseQR and about 2 times faster (1.7 to 2.3), on matrices of this form only. LAPACK has no QR factorisation for bands.
* The normal equations are 1.5 to 6 times faster. For the minimum norm they are as accurate until they fail, at a condition number of about
  1e8; for least squares they lose twice the digits.
* The rank. A band can be almost singular without any small pivot, so the smallest singular value is estimated, and if it is doubtful the
  triangular factor is factorised again, transposed. On 12,080 random staircases, half of them with proportional rows and columns, 2 ranks
  were wrong in 24,160 solutions; by the pivots alone they were 4,186.

Full output: `docs/results/benchmark_banded_qr.txt`.

## The tables of AB91

Tables 1 and 2 of AB91 compare Huang's method and implicit QR in single precision on five Harwell-Boeing matrices, with
`x* = (1, ..., n)`. The computer was a DEC 1091, whose numbers have 27 bits, three more than a `float` of today. `examples/abaffy_harwell_tables.cpp`
runs the methods also with numbers of 27 bits. Relative residual and relative error:

| Matrix | Method | AB91, table 1 | 27 bits, here |
|---|---|---|---|
| gre_115 | Huang | 1.7e-8, 5.9e-8 | 1.5e-8, 5.9e-8 |
| | implicit QR | 3.8e-8, 8.1e-8 | 3.7e-8, 7.0e-8 |
| gre_185 | Huang | 4.2e-8, 1.2e-3 | 1.6e-4, 1.1e-3 |
| | implicit QR | 1.1e-5, 1.7e-3 | 2.6e-5, 6.8e-3 |
| gre_216a | Huang | 2.7e-8, 6.4e-8 | 1.4e-8, 1.5e-7 |
| | implicit QR | 9.6e-8, 1.5e-7 | 3.6e-8, 7.7e-8 |
| gre_216b | Huang | 2.4e-7, 1.0e-2 | 2.5e+4, 3.1e+4 |
| | implicit QR | 7.8e-3, 5.1e+5 | 9.0e-3, 6.2e+5 |
| gre_343 | Huang | 3.1e-8, 6.2e-8 | 1.6e-8, 8.2e-8 |
| | implicit QR | 1.4e-7, 1.6e-8 | 3.7e-8, 1.1e-7 |

* **Eight of the ten rows are found again**, within a factor of 7. On gre_343 the paper gives for implicit QR an error 8 times smaller than
  the residual, which is probably a misprint: we find 1.1e-7.
* **Huang on gre_185 and gre_216b** is better in the paper: in the residual on the first, in everything on the second. The formulas of the
  paper leave some choices open (the form of the denominator, how an equation is given up), so this is not a contradiction. On gre_216b,
  almost singular, the paper explains the good solution by the property of minimum norm. This is plausible: if the equations whose new part
  is below 1e-3 are given up, the error is 2e-2 to 9e-2 here too. With the tolerance printed in the table, 1e-9, it is not.
* **The conclusion of the paper holds only against implicit QR.** "The symmetric update algorithm seems to be better than the QR algorithm":
  true for most rows, but Huang with reprojection, the implicit LX method and Gaussian elimination with partial pivoting are as good on the
  easy matrices, and on gre_185 their residual is 1e-8.
* The paper says, without numbers, that implicit LU was "much worse". We confirm it: on gre_115 the error is 7e-2 against 6e-8. The cause is
  the lack of pivots: the implicit LX method, which is implicit LU with exchanges of columns, has 4e-8.
* Table 2 uses "symmetric versions" of the matrices that the paper does not describe. With the symmetric part `(A + A^T) / 2`, a guess of ours, the
  residuals are of the same order and the errors on three matrices up to about 30 times larger, so the matrices are probably not the same.

Full output: `docs/results/abaffy_harwell_tables.txt`.

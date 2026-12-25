# Iterative refinement and other ideas from the original Bergamo codes

Headers: `iterative_refinement.hpp`, `implicit_qr.hpp`, `least_squares.hpp`, `krylov.hpp`, `kkt.hpp`. C interface:
`absp_dlstsq_refined`. Measurements: `examples/benchmark_refinement.cpp`, output in `docs/results/benchmark_refinement.txt`.

The ideas come from the DMSIA reports 89/14, 24/2000, 25/2000, 3/2002 and 10/2004 (keys BOD89, BOD00a, BOD00b, BOD02 and
SB04 in `papers/LITERATURE.md`). The code is written from scratch, from the formulas: no original listing is copied here.

## 1. Iterative refinement

The error of any direct method in double precision, ABS or LAPACK, grows like `cond(A) * 1e-16`. Refinement solves the
system, computes the residual `r = b - A x` with more digits, solves `A d = r` with the same factors and corrects `x`.
Abspack1 (SB04) factors in single precision and computes only the residual in double. The library generalises this:

- the factors are in `float`; if they are not enough (from about cond 1e7 up) the computation restarts with factors in
  `double`;
- the residual is computed with twice the digits of double precision (`detail::TwofoldSum`, error-free sums and products
  with `std::fma`);
- the iterations stop when the correction is negligible, when it stops decreasing, or after `max_iter` steps.

```cpp
absla::RefinedResult r = absla::solve_refined(A, b);          // systems, also with redundant equations
absla::RefinedResult s = absla::least_squares_refined(A, b);  // m >= n least squares, m < n minimum norm
// r.x, r.converged, r.iterations, r.factors, r.corrections[0] = estimate of the error without refinement
```

Median relative error on 11 random matrices (systems 60 x 60, least squares 120 x 60 with a large residual):

| cond(A) | ABS LX | `dgesv` | `dsgesv` | refined ABS | ABS least squares | `dgels` | refined ABS |
|---|---|---|---|---|---|---|---|
| 1e2 | 5e-15 | 4e-15 | 3e-15 | < 1e-16 | 4e-15 | 5e-15 | < 1e-16 |
| 1e6 | 2e-11 | 9e-12 | 1e-11 | < 1e-16 | 8e-12 | 2e-11 | < 1e-16 |
| 1e10 | 2e-7 | 6e-8 | 6e-8 | < 1e-16 | 9e-8 | 2e-7 | < 1e-16 |
| 1e14 | 9e-4 | 4e-4 | 4e-4 | < 1e-16 | 1e-3 | 1e-3 | < 1e-16 |

The reference solution of the table is the one refined with factors in `double`: this is why from 1e8 up the error of the
refined method is zero by construction. The independent check is in `test_iterative_refinement`: integer Hilbert matrices
with a solution chosen in advance, up to cond 1.6e13, where the error goes from 0.4 (LX), 2e-5 (least squares) and 3e-5
(minimum norm) to zero.

What it means and what it does not:

- The solution is exact **for the numbers written in `A` and `b`**. If the data are measurements with 6 digits, the extra
  digits of `x` say nothing about the measured phenomenon. Refinement is useful with exact data (integers, models) and to
  obtain a reliable estimate of the error.
- LAPACK's `dsgesv` uses the same idea as the original, but computes the residual in double precision. So it reaches the
  accuracy of `dgesv` and no more.
- With incomplete rank the refinement of least squares does not apply: the solution depends discontinuously on the data.
  The result is that of `least_squares_min_norm`, with `converged = false`.
- For least squares `x` and the residual are refined together (Björck's augmented system). Refining `x` alone converges to
  a wrong point when the residual is large.
- Least squares scale the columns, so the iteration works on other unknowns than those of the user. An unknown can be
  negligible among the first and the largest among the second. Up to 2.1.0 only the first were checked, and with rows and columns on very
  different scales (cond above 1e19 in the cases found) the function could declare success with a wrong unknown. Now both must converge.
  If they do not, the result says so, sometimes even with 12 or 13 correct digits.
- That check was not enough. When an unknown is 1e-10 times the others or less in the scaled problem, its corrections can tend to
  zero while it is still wrong: the large unknowns, rounded to 1e-16, leave a residual that cannot be removed, and through the
  rounding errors of the factors it reaches the small one. In such cases the unknowns are now stored in two parts (as in Demmel,
  Hida, Riedy and Li 2009), the residual has one more level of precision, and a bound of the error that remains counts as part of
  the correction. The test starts when two column scales differ by more than 1e10. On 1125 random problems with scales down to
  2^-300, compared with exact rational arithmetic, `absp_dlstsq_refined` was wrong and said "converged" 35 times, and now never;
  `least_squares_refined` 61 times, and now never. The answers no longer depend on the processor. The price: on exactly
  triangular matrices with scales of 1e-45 or less (1e-30 is still fine) the C function was right, and now it says "not converged".

**Time.** With n = 400 and no BLAS, refining the LX costs about as much as the plain solution, because the factors in
`float` are faster. `absp_dlstsq_refined` (factors in `double`, BLAS) costs 25-40% more than `absp_dlstsq`.

### GMRES between `float` and `double`

When the factors in `float` are not enough, `solve_refined` tries to use them as a preconditioner of GMRES for the system of
the correction (Carson and Higham 2017, 2018) before factoring again in `double`. Their theory is about LU: for the implicit
LX we only have measurements. Times in ms with n = 800, one thread, no BLAS (GMRES iterations in brackets, `-` = does not
converge):

| singular values | cond(A) | `float` only | GMRES without limit | default | without GMRES | `double` only |
|---|---|---|---|---|---|---|
| one small, the others 1 | 1e8 | - | 113 (10) | 113 | 218 | 130 |
| | 1e12 | - | 121 (16) | 107 | 185 | 119 |
| arithmetic progression | 1e8 | - | 120 (9) | 119 | 224 | 136 |
| | 1e12 | - | 104 (19) | 104 | 181 | 119 |
| geometric progression | 1e8 | - | 665 (621) | 186 | 170 | 100 |
| | 1e12 | - | 5866 (3764) | 195 | 180 | 113 |

- **How far it converges.** `float` alone stops between 1e6 and 1e8. With GMRES, in a prototype without checks, it reaches
  1e14 with all three spectra. The library stops at an estimate of about 1e12, because beyond that a singular matrix cannot
  be told apart reliably; then it uses `double`.
- **What it costs.** It needs about as many iterations as there are singular values below the precision of `float`. If they
  are few, the time is almost halved. If they are many, GMRES is up to 50 times slower than new factors.
- **Default.** GMRES is active from n = 200, with at most n/40 iterations (at least 16), then `double`. When the attempt fails
  the time grows by about 10%. It is set with `RefinedOptions::gmres_iterations` (0 = never).
- With this code without BLAS, starting directly from `double` costs about as much as the best case with GMRES. The advantage
  of `float` may grow where single precision is much faster, as on a GPU: this was not measured here.

### Singular matrices taken for regular ones

Rounding can make a dependent equation look independent. If the system is compatible, refinement converges all the same,
and the rank was wrong with `converged = true`: 189 cases out of 4000 integer matrices of rank n-1 (n between 25 and 59).
Now, when the factors do not show clearly that the equations are independent, the same factors refine a system with a random
right-hand side, which cannot converge with dependent equations. After the correction: 0 errors on the same 4000 matrices and
no more regular matrices rejected, up to cond 1e15. Matrices with cond(A) above about 1e4 cost a few more steps.
`least_squares_refined` did not have the defect (0 cases out of 30000).

## 2. Implicit QR in the 1989 form

The BOD89 code computes the same vectors with another arithmetic: `v_k` comes from the column `a_k` by modified Gram-Schmidt,
not from the product `A p_k`. It is switched on with `ImplicitQrOptions::gram_schmidt`. Problems 60 x 20 with `b` in the range
of `A`:

| cond(A) | `v = A p` | Gram-Schmidt | `dgels` |
|---|---|---|---|
| 1e4 | 2.4e-13 | 1.3e-13 | 9.1e-14 |
| 1e8 | 2.5e-9 | 5.0e-10 | 7.3e-10 |
| 1e12 | 5.8e-5 | 6.8e-6 | 4.9e-6 |
| 1e14 | 4.5e-3 | 7.9e-4 | 7.1e-4 |

The gain is there when the residual is small. With a residual of 1e-6 the two forms are equivalent, so the default stays as
before.

## 3. Incomplete rank and minimum norm

`least_squares_min_norm` used Algorithm 1 of Spedicato-Bodon 1993 (extended system), which loses accuracy like `cond(A)^2`.
It now uses Algorithm 5 (Gram-Schmidt) with scaled rows and columns. The old form remains under the name
`least_squares_extended_system`, for comparison. There are two other ways: `ImplicitQrOptions::min_norm` and
`implicit_lx_least_squares`, which works on the factors of the implicit LX. Matrices 100 x 40 of rank 30:

| cond | Algorithm 1 | `least_squares_min_norm` | implicit QR | implicit LX | `dgelsd` |
|---|---|---|---|---|---|
| 1e2 | 3e-13 | 3e-15 | 3e-15 | 3e-14 | 4e-15 |
| 1e6 | 2e-5 | 1e-11 | 1e-11 | 2e-10 | 1e-11 |
| 1e10 | no digit | 8e-8 | 1e-7 | 7e-7 | 8e-8 |

The implicit LX loses about one digit compared with the others. Without the row exchange it lost two, because the dependent
rows had large multipliers: now they are bounded by 2.

## 4. Limited reorthogonalisation

SB04 reorthogonalises the residuals and directions of conjugate gradients and of Craig against a limited number of vectors,
the first ones computed. In `krylov.hpp`: `IterativeOptions::reorth_vectors` (how many vectors), `reorth_first` (the first
instead of the last), `reorthogonalize_directions`. Steps for n = 200 and tolerance 1e-10:

| Vectors kept | CG, cond 1e6: last | first | Craig, cond 1e3: last | first |
|---|---|---|---|---|
| none | 2435 | | 3021 | |
| 20 | 2241 | 1657 | 2677 | 2068 |
| 100 | 792 | 260 | 1009 | 311 |
| 150 | 296 | 174 | 417 | 189 |
| all | 173 | | 184 | |

Keeping the first vectors, as Abspack1 did, is clearly better than keeping the last ones. If memory allows, full
reorthogonalisation remains the best choice. These are only two matrices, one per method, with eigenvalues in geometric
progression: the effect may be different with other spectra.

## 5. KKT systems

Two new variants: `solve_kkt_one_sided` (implicit LX on the constraints, then a non-symmetric reduction) and
`solve_kkt_huang` (modified Huang on the whole system). Median error with 100 unknowns:

| Constraints, cond(G) | full | null space | non-symmetric | modified Huang |
|---|---|---|---|---|
| 20, 1e2 | 5e-15 | 1e-14 | 5e-15 | 3e-14 |
| 20, 1e8 | 3e-10 | 6e-10 | 3e-10 | 8e-5 |
| 80, 1e2 | 4e-15 | 3e-15 | 3e-15 | 2e-15 |
| 80, 1e8 | 3e-14 | 4e-14 | 2e-14 | 4e-13 |

The method with the non-symmetric reduction is as accurate as the others. Huang's is 4-10 times slower and loses many digits
when `G` is ill-conditioned: it is needed only when the minimum is not unique and the one of minimum norm is wanted.

## 6. What is left out

- Tables 6 and 7 of SB04 use Harwell-Boeing matrices, which could not be downloaded from here. The tests of section 4 use
  constructed matrices.
- An automatic comparison with the original codes requires the permission of the authors and of the University.

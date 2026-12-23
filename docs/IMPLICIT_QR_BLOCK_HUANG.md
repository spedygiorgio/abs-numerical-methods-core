# Implicit QR with reprojection and block modified Huang

Two missing points flagged by chapter 11 of Spedicato and Xia, *ABS methods for nonlinear optimization*, in
E. Spedicato (ed.), *Algorithms for Continuous Optimization*, NATO ASI 434, Kluwer 1994, pp. 333-356
(`papers/LITERATURE.md`, key NATO94; PDF kept locally only).

Code:

| file | content |
|---|---|
| `cpp/include/absla/implicit_qr.hpp` | compact implicit QR for least squares, with reprojection of the search and/or scaling vectors; `solve(b)` reuses the factors (MP93 Alg. 6) |
| `cpp/include/absla/block_huang.hpp` | block modified Huang, in factored form (orthonormal basis Q), `double` or `float`, optional OpenMP |
| `cpp/tests/test_implicit_qr.cpp` | 34 checks (in ctest) |
| `cpp/tests/test_block_huang.cpp` | 18 checks (in ctest) |
| `cpp/examples/benchmark_implicit_qr.cpp` | effect of the reprojection; output in `docs/results/benchmark_implicit_qr.txt` |
| `cpp/examples/benchmark_bodon93.cpp` | repetition of Bodon's table (1993); output in `docs/results/benchmark_bodon93.txt` |

Machine of the measurements: Xeon 2.1 GHz, 4 cores, `cmake -DABSLA_NATIVE=ON`, LAPACK = OpenBLAS.

## 1. Implicit QR with reprojection

### What the source says

Section 5 of the chapter: *"the best results have been obtained using a version of the implicit QR algorithm where the
reprojection technique is applied both to the search and the scaling vectors"* (Spedicato-Bodon 1992, Ricerca Operativa
22, 43-55, which we do not have). The chapter gives no formulas; those implemented are our reading, derived from the ABS
identities and documented in the header of the file:

- **reprojection of the search vector**: `p_i <- H_i^T p_i` (with `H_1 = I` the Abaffian is idempotent, so in exact
  arithmetic nothing changes; it is the same idea as modified Huang);
- **reprojection of the scaling vector**: `v_i <- v_i - sum_j v_j (v_j^T v_i)/(v_j^T v_j)`. In exact arithmetic `v_i` is
  already orthogonal to the previous ones. The scaled class admits any `v_i` with `v_i^T A p_i != 0`, and the new `v_i`
  stays in `Range(A)`, so after n steps the least-squares solution is still obtained.

**Confirmation of 2026-12-23.** Bodon's original code (DMSIA report 24/2000, scan from the Bergamo library) has a
reprojection option that gives errors of the same order as our default: 1e-11, 3e-7 and 1e-5 against 1e-11, 2e-7 and
7e-6 at cond about 1e6, 1e10 and 1e12. The comparison is in `docs/ROADMAP.md`, section 6.

The compact form stores only the upper triangle of the Abaffian, like the implicit LU (math/0105075, Algorithm 3).
Without reprojection it reproduces `solve_generic(params::implicit_qr())` step by step (checked in the tests).

### What is measured (m = 240, n = 60, cond from 1e4 to 1e15)

1. **The solution x does not improve.** The algorithm computes `alpha_i = v_i^T r_i / delta_i` with the updated residual.
   It therefore behaves like modified Gram-Schmidt on the augmented matrix `[A b]`: the forward error stays within a
   factor 2-10 of Householder (LAPACK `dgels`) with or without reprojection. Example, cond 1e12: Householder 8.2e-6,
   implicit QR 2.6e-5, with both reprojections 3.6e-5. **We do not reproduce** the superiority over NAG/LINPACK reported
   in the chapter.
2. **The orthogonality of the v_i is restored.** Without reprojection `max |cos(v_i, v_j)|` is 1e-8 at cond 1e8 and 0.1
   at cond 1e15; with the reprojection of the scaling vectors it stays at 1e-16. Reprojecting only the search vectors
   reduces it about 3 times.
3. **This is what matters to reuse the factors.** With the factors P, V of a run, a new right-hand side is solved in
   O(mn) with `x = sum p_t (v_t^T b)/delta_t` (MP93 Algorithm 6, now `ImplicitQrResult::solve`). That formula depends
   entirely on the orthogonality:

   | cond | Householder | implicit QR | + reprojection of the scaling vectors | + both |
   |---|---|---|---|---|
   | 1e8 | 5.0e-10 | 1.8e-1 | 4.1e-9 | 4.1e-9 |
   | 1e12 | 3.8e-6 | 2.2e+6 | 2.4e-5 | 1.4e-5 |
   | 1e14 | 1.9e-4 | 8.1e+10 | 3.6e-3 | 1.0e-3 |

   Without reprojection the factors are unusable already at cond 1e8; with reprojection they give the same accuracy as
   the original run. This is probably the meaning of Bodon's advice, because his Algorithm 6 (MP93) uses exactly this
   formula. `least_squares_from_qr_factors` of `least_squares.hpp` used this formula with factors without reprojection and
   therefore had the same limit. Now it repeats the ABS steps with the stored vectors (forward substitution with
   `V^T A P`), which does not require orthogonality: at cond 1e12 the error is 1.3e-5 against 4.5e-6 for Householder. It
   breaks only towards cond 1e14. For the factors of `implicit_qr.hpp` there is an overload that uses `solve`.
4. **Cost.** On 2000 x 1000: implicit QR 2.4 s, with both reprojections 5.5 s, LAPACK `dgels` 0.14 s (scalar code
   against BLAS-3).

## 2. Block modified Huang

### What the source says

Bodon's table (DMSIA report 9/93), cited in section 4.7: Alliant FX/80, single precision, random integer matrix and
solution. In 1993 MHUANGBLOCK was the fastest (66 Mflop at n = 500, 4.2 s against 6.2 s for LAPACK) and MHUANG the most
accurate (ER2 4e-7 against 8e-6 for LAPACK).

### Implementation

Factored form: instead of the matrix H (n x n) an orthonormal basis Q of the rows already processed is kept, and
`H y = y - Q (Q^T y)`. For a block of k rows:

1. the whole block is projected against the "old" Q with two matrix-matrix products, repeated twice (the reprojection of
   modified Huang);
2. inside the block, row by row: modified Gram-Schmidt (twice) against the new vectors of the block, dependence test,
   then the Huang step `x <- x + q (b_j - a_j^T x)/(a_j^T q)`.

With `block = 1` one gets modified Huang row by row. The result agrees with the dense modified Huang of `classic.hpp` to
1e-14 for every block size (test). Dependent rows are skipped, incompatible systems reported, and from `x_1 = 0` the
minimum-norm solution is obtained.

### Results (one core; ER1 = relative error on x, ER2 = residual / ||b||)

Single precision, as in 1993:

| n | algorithm | ER1 | ER2 | seconds |
|---|---|---|---|---|
| 500 | LAPACK sgesv | 3.9e-5 | 3.4e-6 | 0.0024 |
| 500 | MHUANG (block 1) | 1.1e-5 | 6.1e-7 | 0.099 |
| 500 | MHUANGBLOCK (64) | 5.2e-6 | 2.7e-6 | 0.047 |
| 1000 | LAPACK sgesv | 3.7e-4 | 6.8e-6 | 0.021 |
| 1000 | MHUANG (block 1) | 2.4e-5 | 8.9e-7 | 1.04 |
| 1000 | MHUANGBLOCK (64) | 7.4e-5 | 2.0e-6 | 0.36 |

Double precision, n = 1000: LAPACK dgesv 0.048 s; MHUANG with dense H 1.99 s; factored MHUANG 1.29 s; MHUANGBLOCK 0.69 s
(0.23 s with 4 threads, against 0.034 s for dgesv with 4 threads).

### Correction of 2026-12-22: ill-conditioned systems

The first version lost accuracy with large blocks. Inside the block the rows were reprojected only against the vectors of
the block itself: if a row became much shorter, the errors along the **previous** basis remained and, after
normalisation, became large. Now, when the length falls below half, the row is reprojected on the whole basis (the
compiled library already did so). Error on x, n = 100, median of 11 systems
(`docs/results/benchmark_block_huang_accuracy.txt`):

| cond | block 1 | block 64, before | block 64, after |
|---|---|---|---|
| 1e6 | 1.9e-11 | 9.5e-11 | 2.0e-11 |
| 1e10 | 1.1e-7 | 1.1e-5 | 1.1e-7 |
| 1e14 | 8.8e-4 | 1.6 | 1.1e-3 |

With n = 1000 the time grows by 5-10% (average of 5 measurements, with fluctuations of the same size). Bodon's tables above
predate the correction. Redone afterwards, they give similar errors and smaller residuals for MHUANGBLOCK: in single
precision, ER2 7.9e-7 instead of 2.7e-6 at n = 500 and 9.5e-7 instead of 2.0e-6 at n = 1000.

### What follows

- **The 1993 accuracy is reproduced.** In single precision modified Huang has an error 3-15 times smaller than LAPACK and a
  residual 2-8 times smaller. The numbers are close to Bodon's (n = 500: ER1 1.1e-5 against 2e-5 in the table, ER2 6e-7
  against 4e-7). The block version has a somewhat worse residual than the row-by-row version, as in the original table
  (ER1 4e-6 against 7e-7 at n = 100). In double precision all the methods are at the level of `n eps`.
- **The relative speed is not.** The block makes modified Huang 2-3 times faster than the row-by-row version and about 3
  times faster than the one with dense H (at n = 2000 with 4 threads: 1.6 s against 15 s). LAPACK, however, is 10-20 times
  faster: Huang does 6 times more operations than LU (4n^3 against 2n^3/3) and OpenBLAS is much more optimised than our
  scalar C++. In 1993 the advantage came from the Mflop reachable on the Alliant, not from the operation count.
- **Where it makes sense to use it**: when the minimum-norm solution and an orthonormal basis of the row space (and hence
  of the null space) are needed, with rank detection, or when working in single precision and the residual matters.

## Possible next steps

- A block version of the implicit QR (same technique as point 2, applied to the columns).
- Find Spedicato-Bodon 1992 (Ricerca Operativa 22), or the DMSIA report 89/13 with the same title, for the experiments.
  The original codes (DMSIA 89/14 and 24/2000) were found and compared.

The 1989 variant (DMSIA 89/14) is now the `gram_schmidt` option: measurements in `docs/ITERATIVE_REFINEMENT.md`.

# Conjugate-type methods of the 1989 book

Code: `cpp/include/absla/conjugate_type.hpp`. Tests: `test_conjugate_type`. Benchmark: `benchmark_conjugate_type`, output in
`docs/results/benchmark_conjugate_type.txt`. From C and Rust: `ABSP_FRIDMAN` and `ABSP_BICG` in `absp_dsparse_krylov` and `absp_dkrylov`.

Source: J. Abaffy, E. Spedicato, *ABS Projection Algorithms*, Ellis Horwood, 1989 (key AS89), chapter 8, which divides the scaled ABS class into
eight subclasses. The library already had the main methods of four of them (Huang, conjugate gradients, implicit QR, GMRES,
Craig). Here are the others.

| Function | Matrix | Subclass | Products for each step | Vectors |
|---|---|---|---|---|
| `fridman` | symmetric, also indefinite | S1, scaled Huang | 1 | 8 |
| `lanczos_cg` | symmetric positive definite | S2, conjugate directions | 1 | 6 |
| `voyevodin`, with `preconditioned_cg` and `complete_hermitian_cg` | see below | S5, Voyevodin | 1 | 5, and the preconditioner |
| `bicg` | square | S6, Hegedüs-Bodócs, "Lanczos type" | 2 | 7 |
| `hb_tridiagonal` | square | S6, Hegedüs-Bodócs, "Hestenes-Stiefel type" | 2 | 7 |
| `params::b_conjugate_residuals`, `params::krylov_sequence` | small and dense | S7, S8 | engine `solve_generic` | n |

## In short

- **Symmetric indefinite systems.** Until now the iterative methods for them were GMRES, which stores a vector for each step, and Craig, which works with the
  square of the condition number. `fridman` needs 8 vectors. **It is not faster than MINRES**, the usual method: to reach the same error it takes
  about 12% more products (median on 109 matrices of the SuiteSparse collection). What it can offer is a more accurate limit on ill-conditioned
  systems: see "Fridman against MINRES". In exact arithmetic it is the method SYMMLQ of Paige and Saunders (1975).
- **Nonsymmetric systems.** On convection-diffusion problems `bicg` is the fastest method of the library and needs 7 vectors. Its
  residual is irregular, and it can stop on a division by zero. GMRES does not, and uses fewer products when it can store all its vectors.
- **Positive definite systems.** `preconditioned_cg` with the incomplete Cholesky factorization takes 32 steps instead of 649 on the Poisson problem with
  90,000 unknowns, and a fifth of the time.
- `complete_hermitian_cg`, `lanczos_cg` and `hb_tridiagonal` were never the best choice in our tests: LSQR is faster than the first, `cg` than
  the second, `bicg` than the third. They are here because they belong to the class.
- **All the theorems we tried are confirmed** (list below), and **five formulas of the chapter have misprints**.

## Fridman's method

The original recurrence is unusable: with condition number 10 it stops at a residual of 3e-8. The book recommends the stabilised form of
Freund (1983). Three observations that are not in the book:

1. **It costs one product for each step, like the original.** The formulas (8.15)-(8.17) contain A²p and A³p, and the book counts the products saved by the ABS form as
   an advantage. But if q_i is the vector with p_i = A q_i, both sequences obey the same recurrence, and no more products are needed.
2. **The gain does not come from orthogonality.** The book relates the stability of Freund's form to the reprojection of the directions, as in the
   modified Huang method. We kept the directions orthogonal to all the digits and compared the two formulas of the step:

   | n = 100, cond(A) | original step, orthogonal directions | Freund's step, orthogonal directions |
   |---|---|---|
   | 1e1 | 8e-8 | 4e-15 |
   | 1e2 | 8e-8 | 1e-13 |
   | 1e4 | 1e-6 | 5e-10 |

   (relative error). The original computes r^T p_{i-1} and divides it by a number that can be small. Freund's form computes the
   step that reduces the error the most, whatever happened before.
3. **Freund's form is not stable enough either.** The rounding errors of q_i obey the recurrence of the Lanczos vectors, whose solutions can grow without bound.
   Continued past the accuracy it could reach, the iteration ended in overflow in 150 of 654 runs with SuiteSparse matrices, sometimes before a useful accuracy.

For this reason `fridman` no longer uses the vectors q_i. It computes the same points as SYMMLQ does: Lanczos vectors that start from b, and plane rotations
that make the tridiagonal matrix triangular; the rotated vectors are the directions p_i. The identity is not ours: Freund (report RIACS 88.44, 1988, remark 2)
attributes it to Fletcher (1976), which we have not read. `test_conjugate_type` checks that the points are still those of the ABS form. On the Poisson problem
with 900 unknowns, shifted by 0.05, the best residual goes from 1.5e-11, followed by overflow, to 2e-16, with no growth in 5000 steps.

Without re-orthogonalisation the steps needed grow with the condition number, as for MINRES: 172, 768, 2791 for condition 10, 100, 1000 with n = 200, against
at most 200 with it. With condition 1e4 neither of the two reaches 1e-10 in 4000 steps.

## Fridman against MINRES

An earlier version of this page said that the error of Fridman's method is 2 to 18 times smaller than that of MINRES. That is true when both stop at the same **residual**, and
it is misleading: the method that minimises the error reaches a given residual later, after more work. At the same **error** the result is the opposite.

The matrices are all those of the SuiteSparse collection that are real, not binary, symmetric, not declared positive definite, of order 100 to 20,000, with at most
1,000,000 elements, graphs excluded: 205. We left out 60 with estimated condition number 1e13 or more, 21 definite, 8 with empty rows, 5 singular and 2 that took too long to prepare.
For each of the other 109 there are two right-hand sides (random solution, random b) and at most min(10 n, 20,000) products. Residuals and errors are the true ones of the original system.

| Medians, in brackets 10th and 90th percentile | no preconditioner | diagonal scaling | incomplete LDL^T, with \|D\| |
|---|---|---|---|
| systems | 218 | 218 | 218 |
| error 1e-6 reached: Fridman, MINRES | 54, 53 | 152, 148 | 115, 119 |
| same residual 1e-8: error of MINRES / error of Fridman | 14 (0.8-75) | 13 (1.6-146) | 1.0 (0.3-4.8) |
| same error 1e-6: products of Fridman / products of MINRES | 1.10 (1.02-1.17) | 1.12 (1.02-1.22) | 1.12 (1.03-1.32) |
| smallest error of the whole run at least 10 times better: Fridman, MINRES | 22, 4 | 62, 11 | 5, 22 |

- At the same error Fridman takes more products in 296 of 315 cases, as many in 14, fewer in 5. MINRES stopped at 1e-10 costs as much as Fridman stopped at 1e-8 (-3% to +3%), and its
  error is 8 to 80 times smaller.
- The last row is the only merit left. With diagonal scaling the best error that Fridman can reach is at least 10 times better in 28% of the systems, and at least 10 times worse in 5%. It agrees with the analysis of Sleijpen, van der Vorst and
  Modersitzki (SIAM J. Matrix Anal. Appl. 22, 2000): the rounding errors of MINRES can grow with the square of the condition number, those of SYMMLQ do not.
- The 109 matrices belong to 29 families, some of them large. The medians by family are the same within 0.02 for the products.
- We counted products and did not compare times.

## Voyevodin's class

The matrices B and C must satisfy `C A B C^-1 = a I + c B^T A^T` (8.102). The book computes the coefficient beta with a second product. When C
is symmetric it is not needed: beta_i = c ρ_{i+1} / ρ_i with ρ_i = r_i^T C r_i (derivation in the header).

| B, C | A | Method |
|---|---|---|
| I, I | symmetric positive definite | conjugate gradients |
| A^T, I | nonsingular | Craig |
| A^T, A A^T | nonsingular | conjugate gradients on the normal equations |
| M^-1, M^-1, M close to A | symmetric positive definite | preconditioned conjugate gradients (c = 1) |
| M^-1, M^-1, M = (A + A^T)/2 | nonsymmetric, M positive definite | complete Hermitian decomposition (c = -1) |

## Hegedüs-Bodócs

The two examples of the book are methods known today by other names. The Lanczos type is the **biconjugate gradient** method. The Hestenes-Stiefel type
builds two different orthogonal bases S and Q such that S^T A Q is **tridiagonal**: the same reduction on which Saunders, Simon and Yip (SIAM J. Numer. Anal. 25, 1988) based
USYMLQ and USYMQR. The recursions of Hegedüs and Bodócs are of 1982. We have not read either of the two papers: the identity comes from the formulas in the book and from the
test on the tridiagonal matrix.

## Results

Tolerance 1e-10 in the first table, 1e-8 in the second; one thread. Steps, and in brackets the relative error.

| Symmetric indefinite, n = 200 | Fridman | Fridman, re-orthogonalised | MINRES | GMRES | Craig (2 products) |
|---|---|---|---|---|---|
| cond 1e1 | 172 (1e-10) | 141 (2e-10) | 169 (3e-10) | 140 (3e-10) | 100 (1e-10) |
| cond 1e2 | 768 (5e-10) | 190 (1e-9) | 745 (2e-9) | 190 (2e-9) | 615 (6e-10) |
| cond 1e3 | 2791 (2e-10) | 199 (1e-8) | 2627 (1e-8) | 200 (6e-14) | 3023 (3e-9) |
| cond 1e4 | not converged | 200 (5e-13) | not converged | 200 (5e-13) | not converged |

| n = 10,000: products, time | Fridman | MINRES | BiCG | Tridiagonal | Craig | GMRES(30) | GMRES |
|---|---|---|---|---|---|---|---|
| Poisson - 0.05 I | 858, 0.10 s | 740, 0.05 s | 1561, 0.10 s | | 17929, 1.2 s | | 716, 3.8 s |
| Poisson - 0.5 I | 2604, 0.27 s | 2508, 0.17 s | 5233, 0.32 s | | 19883, 1.1 s | | not converged in 1500 |
| convection-diffusion, Peclet 0.5 | | | 687, 0.04 s | 4871, 0.29 s | 3707, 0.21 s | 451, 0.09 s | 206, 0.23 s |
| convection-diffusion, Peclet 5 | | | 633, 0.04 s | 2653, 0.17 s | 1633, 0.10 s | 425, 0.08 s | 243, 0.31 s |

The times are single measurements: differences below a factor of 2 mean little. MINRES is in the benchmark program only, as a yardstick.

## Theorems checked

8.5 (Fridman = scaled Huang), corollary 8.1, 8.6, 8.7 (ABS Cholesky and implicit LU have the same directions), 8.9 (Lanczos), 8.10, 8.15, 8.16,
8.18, 8.22, 8.23, 8.26 (S1 and S4 generate the same points), 8.28 (Craig), 8.29 (Voyevodin, five cases), 8.30 (Hegedüs-Bodócs), 8.31, 8.32, 8.33.
Theorem 8.8 was already in `test_krylov`, 8.25 in the tests of the optimally stable class.

## Misprints

| Formula | Printed | Correct |
|---|---|---|
| (8.15), step of the stabilised method | x_{i+1} = x_i - α p_i | x_{i+1} = x_i - α A p_i |
| (8.30), Lanczos, last term | divided by p_i^T A p_i | divided by p_{i-1}^T A p_{i-1}, as in (8.42) |
| (8.100), directions of Craig | r_{i+1} - ‖r_{i+1}‖² (...) | r_{i+1} + ‖r_{i+1}‖² (...) |
| (8.105), Voyevodin | s_{i+1} = r_{i+1} + β_i A B s_i | s_{i+1} = r_{i+1} + β_i s_i, as in (8.121) |
| (8.110), residuals of Voyevodin | β_i | β_{i-1} |

The test program checks the first four numerically. The last one follows from (8.103) and the corrected (8.105).

## Not done

The generalised symmetric and pseudosymmetric algorithms of issue #54 are not defined in this chapter under these names. Subclass S1, "scaled
symmetric", is available as `params::scaled_huang` (with H_1 = I).

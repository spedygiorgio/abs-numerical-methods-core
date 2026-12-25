# Conjugate-type methods of the 1989 book

Code: `cpp/include/absla/conjugate_type.hpp`. Tests: `test_conjugate_type`. Benchmark: `benchmark_conjugate_type`, output in
`docs/results/benchmark_conjugate_type.txt`. From C and Rust: `ABSP_FRIDMAN` and `ABSP_BICG` in `absp_dsparse_krylov` and `absp_dkrylov`.

Source: J. Abaffy, E. Spedicato, *ABS Projection Algorithms*, Ellis Horwood, 1989 (key AS89), chapter 8, which divides the scaled ABS class into
eight subclasses. The library already had the main methods of four of them (Huang, conjugate gradients, implicit QR, GMRES,
Craig). Here are the others.

| Function | Matrix | Subclass | Products for each step | Vectors |
|---|---|---|---|---|
| `fridman` | symmetric, also indefinite | S1, scaled Huang | 1 | 7 |
| `lanczos_cg` | symmetric positive definite | S2, conjugate directions | 1 | 6 |
| `voyevodin`, with `preconditioned_cg` and `complete_hermitian_cg` | see below | S5, Voyevodin | 1 | 5, and the preconditioner |
| `bicg` | square | S6, Hegedüs-Bodócs, "Lanczos type" | 2 | 7 |
| `hb_tridiagonal` | square | S6, Hegedüs-Bodócs, "Hestenes-Stiefel type" | 2 | 7 |
| `params::b_conjugate_residuals`, `params::krylov_sequence` | small and dense | S7, S8 | engine `solve_generic` | n |

## In short

- **Symmetric indefinite systems.** Until now the iterative methods for them were GMRES, which stores a vector for each step, and Craig, which works with the
  square of the condition number. `fridman` needs 7 vectors. It takes from 2% to 15% more products than MINRES, the usual method, and slightly more
  memory. In exchange it minimises the error and not the residual: when both reach the same residual, its error is from 2 to 18 times smaller.
- **Nonsymmetric systems.** On convection-diffusion problems `bicg` is the fastest method of the library and needs 7 vectors. Its
  residual is irregular, and it can stop on a division by zero. GMRES does not, and uses fewer products when it can store all its vectors.
- **Positive definite systems.** `preconditioned_cg` with the incomplete Cholesky factorization takes 32 steps instead of 649 on the Poisson problem with
  90,000 unknowns, and a fifth of the time.
- `complete_hermitian_cg`, `lanczos_cg` and `hb_tridiagonal` were never the best choice in our tests: LSQR is faster than the first, `cg` than
  the second, `bicg` than the third. They are here because they belong to the class.
- **All the theorems we tried are confirmed** (list below), and **five formulas of the chapter have misprints**.

## Fridman's method

The original recurrence is unusable: with condition number 10 it stops at a residual of 3e-8. The book recommends the stabilised form of
Freund (1983). Two observations that are not in the book:

1. **It costs one product for each step, like the original.** The formulas (8.15)-(8.17) contain A²p and A³p, and the book counts the products saved by the ABS form as
   an advantage. But if q_i is the vector with p_i = A q_i, both sequences obey the same recurrence, and no more products are needed.
2. **The gain does not come from orthogonality.** The book relates the stability of Freund's form to the reprojection of the directions, as in the
   modified Huang method. We kept the directions orthogonal to all the digits and compared the two formulas of the step:

   | n = 100, cond(A) | original step, orthogonal directions | stabilised step, orthogonal directions |
   |---|---|---|
   | 1e1 | 8e-8 | 4e-15 |
   | 1e2 | 8e-8 | 1e-13 |
   | 1e4 | 1e-6 | 5e-10 |

   (relative error). The original computes r^T p_{i-1} and divides it by a number that can be small. The stabilised one computes the
   step that reduces the error the most, whatever happened before.

Without re-orthogonalisation the steps needed grow with the condition number, as for MINRES: 172, 765, 2815 for condition 10, 100, 1000 with n = 200, against
at most 200 with it. With condition 1e4 neither of the two reaches 1e-10 in 4000 steps.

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
| cond 1e1 | 172 (2e-10) | 141 (2e-10) | 169 (3e-10) | 140 (3e-10) | 100 (1e-10) |
| cond 1e2 | 765 (5e-10) | 190 (1e-9) | 745 (2e-9) | 190 (2e-9) | 615 (6e-10) |
| cond 1e3 | 2815 (7e-10) | 199 (1e-8) | 2627 (1e-8) | 200 (6e-14) | 3023 (3e-9) |
| cond 1e4 | not converged | 200 (8e-10) | not converged | 200 (5e-13) | not converged |

| n = 10,000: products, time | Fridman | MINRES | BiCG | Tridiagonal | Craig | GMRES(30) | GMRES |
|---|---|---|---|---|---|---|---|
| Poisson - 0.05 I | 854, 0.07 s | 740, 0.05 s | 1561, 0.09 s | | 17929, 1.0 s | | 716, 3.3 s |
| Poisson - 0.5 I | 2615, 0.24 s | 2508, 0.16 s | 5233, 0.30 s | | 19883, 1.1 s | | not converged in 1500 |
| convection-diffusion, Peclet 0.5 | | | 687, 0.06 s | 4871, 0.46 s | 3707, 0.20 s | 451, 0.08 s | 206, 0.21 s |
| convection-diffusion, Peclet 5 | | | 633, 0.03 s | 2653, 0.14 s | 1633, 0.08 s | 425, 0.08 s | 243, 0.28 s |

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

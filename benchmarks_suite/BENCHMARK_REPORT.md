# ABS benchmark suite: numerical profile

This file is written by `scripts/report.py` from `manifest.json`: do not edit it by hand. How to generate the files, the
meaning of the fields, the sources and the known limits are in [README.md](README.md).

**139 problems**: 20 overdetermined, 8 underdetermined, 71 square, 25 rank deficient, 3 incremental, 12 diophantine.

## How to read the tables

* **size** is rows x columns, **rank** the theoretical rank of the problem.
* **kappa** is the condition number in the 2-norm of the matrix in the file: largest singular value divided by the
  smallest one that is not zero in theory. Above 1e10 it is computed with 500 bits, because in doubles it would be
  wrong. A second number in brackets is the condition number before the entries were rounded to double, when it differs.
* **SVD rank** is the rank that `numpy.linalg.matrix_rank` finds with its default tolerance, when it differs.
* **floor** is the relative error (infinity norm) between `x_exact` and the exact solution of the *rounded* system in
  the files. **No method can be blamed for an error of this size**: only errors well above the floor say something about
  the method. A dash means that the comparison does not apply (rounding has raised the rank, the matrix
  is large, or `x_exact` is one of many integer solutions).

## 1. Classical ill-conditioned matrices and ABS literature

| Problem | Type | Size | Rank | SVD rank | kappa | Density | Floor | Why it matters for ABS methods |
|---|---|---|---|---|---|---|---|---|
| `c1_lauchli_over_n10_eps1e-4` | overdetermined | 11 x 10 | 10 |  | 3e4 | 0.18 | 0 | A'A = ee' + eps^2 I: eps^2 = 1e-08 still survives in A'A; shows the cost of forming normal equations |
| `c1_lauchli_under_n10_eps1e-4` | underdetermined | 10 x 11 | 10 |  | 3e4 | 0.18 | 8e-17 | AA' = ee' + eps^2 I: eps^2 = 1e-08 still survives in AA'; shows the cost of forming normal equations; minimum-norm solution |
| `c1_lauchli_over_n10_eps1e-6` | overdetermined | 11 x 10 | 10 |  | 3e6 | 0.18 | 0 | A'A = ee' + eps^2 I: eps^2 = 1e-12 still survives in A'A; shows the cost of forming normal equations |
| `c1_lauchli_under_n10_eps1e-6` | underdetermined | 10 x 11 | 10 |  | 3e6 | 0.18 | 0 | AA' = ee' + eps^2 I: eps^2 = 1e-12 still survives in AA'; shows the cost of forming normal equations; minimum-norm solution |
| `c1_lauchli_over_n10_eps1e-8` | overdetermined | 11 x 10 | 10 |  | 3e8 | 0.18 | 0 | A'A = ee' + eps^2 I: eps^2 = 1e-16 is lost in the sum, so A'A is singular in doubles; shows the cost of forming normal equations |
| `c1_lauchli_under_n10_eps1e-8` | underdetermined | 10 x 11 | 10 |  | 3e8 | 0.18 | 0 | AA' = ee' + eps^2 I: eps^2 = 1e-16 is lost in the sum, so AA' is singular in doubles; shows the cost of forming normal equations; minimum-norm solution |
| `c1_lauchli_over_n10_eps1e-10` | overdetermined | 11 x 10 | 10 |  | 3e10 | 0.18 | 0 | A'A = ee' + eps^2 I: eps^2 = 1e-20 is lost in the sum, so A'A is singular in doubles; shows the cost of forming normal equations |
| `c1_lauchli_under_n10_eps1e-10` | underdetermined | 10 x 11 | 10 |  | 3e10 | 0.18 | 0 | AA' = ee' + eps^2 I: eps^2 = 1e-20 is lost in the sum, so AA' is singular in doubles; shows the cost of forming normal equations; minimum-norm solution |
| `c1_lauchli_over_n100_eps1e-4` | overdetermined | 101 x 100 | 100 |  | 1e5 | 0.02 | 0 | as `c1_lauchli_over_n10_eps1e-4` |
| `c1_lauchli_under_n100_eps1e-4` | underdetermined | 100 x 101 | 100 |  | 1e5 | 0.02 | 6e-17 | as `c1_lauchli_under_n10_eps1e-4` |
| `c1_lauchli_over_n100_eps1e-6` | overdetermined | 101 x 100 | 100 |  | 1e7 | 0.02 | 0 | as `c1_lauchli_over_n10_eps1e-6` |
| `c1_lauchli_under_n100_eps1e-6` | underdetermined | 100 x 101 | 100 |  | 1e7 | 0.02 | 5e-17 | as `c1_lauchli_under_n10_eps1e-6` |
| `c1_lauchli_over_n100_eps1e-8` | overdetermined | 101 x 100 | 100 |  | 1e9 | 0.02 | 0 | as `c1_lauchli_over_n10_eps1e-8` |
| `c1_lauchli_under_n100_eps1e-8` | underdetermined | 100 x 101 | 100 |  | 1e9 | 0.02 | 0 | as `c1_lauchli_under_n10_eps1e-8` |
| `c1_lauchli_over_n100_eps1e-10` | overdetermined | 101 x 100 | 100 |  | 1e11 | 0.02 | 0 | as `c1_lauchli_over_n10_eps1e-10` |
| `c1_lauchli_under_n100_eps1e-10` | underdetermined | 100 x 101 | 100 |  | 1e11 | 0.02 | 0 | as `c1_lauchli_under_n10_eps1e-10` |
| `c1_pei_n20_alpha1e-2` | square | 20 x 20 | 20 |  | 2000 | 1 | 8e-17 | alpha I + ee': n - 1 equal small eigenvalues, so all the rows after the first are nearly dependent.  The entry 1 + alpha is rounded: x_error_from_rounded_data says how much that costs |
| `c1_pei_n20_alpha1e-6` | square | 20 x 20 | 20 |  | 2e7 | 1 | 6e-17 | as `c1_pei_n20_alpha1e-2` |
| `c1_pei_n20_alpha1e-10` | square | 20 x 20 | 20 |  | 2e11 | 1 | 9e-17 | as `c1_pei_n20_alpha1e-2` |
| `c1_pei_n20_alpha1e-12` | square | 20 x 20 | 20 |  | 2e13 | 1 | 9e-17 | as `c1_pei_n20_alpha1e-2` |
| `c1_pei_n50_alpha1e-2` | square | 50 x 50 | 50 |  | 5000 | 1 | 4e-17 | as `c1_pei_n20_alpha1e-2` |
| `c1_pei_n50_alpha1e-6` | square | 50 x 50 | 50 |  | 5e7 | 1 | 5e-17 | as `c1_pei_n20_alpha1e-2` |
| `c1_pei_n50_alpha1e-10` | square | 50 x 50 | 50 |  | 5e11 | 1 | 4e-17 | as `c1_pei_n20_alpha1e-2` |
| `c1_pei_n50_alpha1e-12` | square | 50 x 50 | 50 |  | 5e13 | 1 | 4e-17 | as `c1_pei_n20_alpha1e-2` |
| `c1_pei_n100_alpha1e-2` | square | 100 x 100 | 100 |  | 1e4 | 1 | 5e-17 | as `c1_pei_n20_alpha1e-2` |
| `c1_pei_n100_alpha1e-6` | square | 100 x 100 | 100 |  | 1e8 | 1 | 2e-17 | as `c1_pei_n20_alpha1e-2` |
| `c1_pei_n100_alpha1e-10` | square | 100 x 100 | 100 |  | 1e12 | 1 | 2e-17 | as `c1_pei_n20_alpha1e-2` |
| `c1_pei_n100_alpha1e-12` | square | 100 x 100 | 100 | 1 | 1e14 | 1 | 5e-17 | as `c1_pei_n20_alpha1e-2` |
| `c1_hilbert_n6` | square | 6 x 6 | 6 |  | 2e7 | 1 | 2e-10 | Singular values that decrease geometrically down to and below the rounding unit: separates the methods that keep a small residual from those that do not |
| `c1_hilbert_n8` | square | 8 x 8 | 8 |  | 2e10 | 1 | 6e-7 | as `c1_hilbert_n6` |
| `c1_hilbert_n10` | square | 10 x 10 | 10 |  | 2e13 | 1 | 5e-4 | as `c1_hilbert_n6` |
| `c1_hilbert_n12` | square | 12 x 12 | 12 | 11 | 2e16 | 1 | 0.31 | as `c1_hilbert_n6` |
| `c1_hilbert_n15` | square | 15 x 15 | 15 | 12 | 3e17 (6e20) | 1 | 6.3 | as `c1_hilbert_n6` |
| `c1_pascal_n6` | square | 6 x 6 | 6 |  | 1e5 | 1 | 0 | Integer, unimodular and ill conditioned: no rounding in the data, so every error is due to the method; the integer ABS method solves it exactly |
| `c1_pascal_n8` | square | 8 x 8 | 8 |  | 2e7 | 1 | 0 | as `c1_pascal_n6` |
| `c1_pascal_n10` | square | 10 x 10 | 10 |  | 4e9 | 1 | 0 | as `c1_pascal_n6` |
| `c1_pascal_n12` | square | 12 x 12 | 12 |  | 9e11 | 1 | 0 | as `c1_pascal_n6` |
| `c1_kahan_n30` | square | 30 x 30 | 30 |  | 1e5 | 0.52 | 5e-14 | QR with column pivoting makes no exchange and does not see how small the last singular value is: a hard test for the decision on the rank.  theta = 1.2, no perturbation of the diagonal |
| `c1_kahan_n60` | square | 60 x 60 | 60 |  | 2e10 | 0.51 | 5e-10 | as `c1_kahan_n30` |
| `c1_kahan_n90` | square | 90 x 90 | 90 | 89 | 2e15 | 0.51 | 4e-5 | as `c1_kahan_n30` |
| `c1_micchelli_fiedler_n10` | square | 10 x 10 | 10 |  | 67 | 0.9 | 0 | a_ij = \|i - j\|, the matrix of the published test of the implicit LU method in C++; zero diagonal, so pivoting is needed |
| `c1_micchelli_fiedler_n50` | square | 50 x 50 | 50 |  | 1730 | 0.98 | 0 | as `c1_micchelli_fiedler_n10` |
| `c1_micchelli_fiedler_n200` | square | 200 x 200 | 200 |  | 3e4 | 0.99 | 0 | as `c1_micchelli_fiedler_n10` |
| `c1_micchelli_fiedler_n1000` | square | 1000 x 1000 | 1000 |  | 7e5 | 1 | - | as `c1_micchelli_fiedler_n10` |
| `c1_idf2_100x100` | rank deficient | 100 x 100 | 3 |  | 6.86 | 0.99 | 0 | a_ij = \|i - j\|^2, exact rank 3: Huang without reprojection finds full rank in the paper |
| `c1_idf2_200x40` | rank deficient | 200 x 40 | 3 |  | 233 | 0.99 | 0 | as `c1_idf2_100x100` |
| `c1_idf2_40x200` | rank deficient | 40 x 200 | 3 |  | 233 | 0.99 | 0 | as `c1_idf2_100x100` |
| `c1_idf3_105x95` | rank deficient | 105 x 95 | 2 |  | 1.11 | 0.99 | 0 | a_ij = i + j - (m + n)/2, exact rank 2.  The paper prints an absolute value, but its tables report rank 2, which holds only without it |
| `c1_idf3_95x105` | rank deficient | 95 x 105 | 2 |  | 1.11 | 0.99 | 0 | as `c1_idf3_105x95` |
| `c1_ir500r_n100_pow2-20` | square | 100 x 100 | 100 |  | 1e13 | 1 | 0 | Two rows equal except for 2^-20 in one entry: one small singular value, all the others large |
| `c1_ir500r_n100_pow2-40` | square | 100 x 100 | 100 | 99 | 1e17 | 1 | 0.36 | Two rows equal except for 2^-40 in one entry: one small singular value, all the others large |
| `c1_ir500c_n100_pow2-20` | square | 100 x 100 | 100 |  | 1e13 | 1 | 0 | Two columns equal except for 2^-20 in one entry: one small singular value, all the others large |
| `c1_ir500c_n100_pow2-40` | square | 100 x 100 | 100 | 99 | 1e17 | 1 | 0 | Two columns equal except for 2^-40 in one entry: one small singular value, all the others large |
| `c1_svd_60x40_r25_kappa1e2` | rank deficient | 60 x 40 | 25 |  | 100 | 1 | - | Known rank and known gap: the discarded singular values are at the rounding level, the smallest true one is 1e-2 |
| `c1_svd_60x40_r25_kappa1e6` | rank deficient | 60 x 40 | 25 |  | 1e6 | 1 | - | Known rank and known gap: the discarded singular values are at the rounding level, the smallest true one is 1e-6 |
| `c1_svd_60x40_r25_kappa1e10` | rank deficient | 60 x 40 | 25 |  | 1e10 | 1 | - | Known rank and known gap: the discarded singular values are at the rounding level, the smallest true one is 1e-10, hard to tell apart |
| `c1_svd_40x60_r25_kappa1e2` | rank deficient | 40 x 60 | 25 |  | 100 | 1 | - | as `c1_svd_60x40_r25_kappa1e2` |
| `c1_svd_40x60_r25_kappa1e6` | rank deficient | 40 x 60 | 25 |  | 1e6 | 1 | - | as `c1_svd_60x40_r25_kappa1e6` |
| `c1_svd_40x60_r25_kappa1e10` | rank deficient | 40 x 60 | 25 |  | 1e10 | 1 | - | as `c1_svd_60x40_r25_kappa1e10` |
| `c1_svd_100x100_r60_kappa1e2` | rank deficient | 100 x 100 | 60 |  | 100 | 1 | - | as `c1_svd_60x40_r25_kappa1e2` |
| `c1_svd_100x100_r60_kappa1e6` | rank deficient | 100 x 100 | 60 |  | 1e6 | 1 | - | as `c1_svd_60x40_r25_kappa1e6` |
| `c1_svd_100x100_r60_kappa1e10` | rank deficient | 100 x 100 | 60 |  | 1e10 | 1 | - | as `c1_svd_60x40_r25_kappa1e10` |
| `c1_svd_200x120_r80_kappa1e2` | rank deficient | 200 x 120 | 80 |  | 100 | 1 | - | as `c1_svd_60x40_r25_kappa1e2` |
| `c1_svd_200x120_r80_kappa1e6` | rank deficient | 200 x 120 | 80 |  | 1e6 | 1 | - | as `c1_svd_60x40_r25_kappa1e6` |
| `c1_svd_200x120_r80_kappa1e10` | rank deficient | 200 x 120 | 80 |  | 1e10 | 1 | - | as `c1_svd_60x40_r25_kappa1e10` |

## 2. Ill-conditioned regression on real data

| Problem | Type | Size | Rank | SVD rank | kappa | Density | Floor | Why it matters for ABS methods |
|---|---|---|---|---|---|---|---|---|
| `c2_nist_longley` | overdetermined | 16 x 7 | 7 |  | 5e9 | 1 | 5e-16 | Macroeconomic data, strongly collinear: the historical test of regression programs |
| `c2_nist_filip` | overdetermined | 82 x 11 | 11 | 10 | 2e15 | 1 | 2e-8 | Polynomial of degree 10: many programs refuse it or lose all the digits.  NumPy's default tolerance finds rank 10 |
| `c2_nist_wampler1` | overdetermined | 21 x 6 | 6 |  | 6e6 | 0.96 | 0 | Polynomial of degree 5 on 0..20; from 3 to 5 only the size of the residuals grows, which shows the term with the square of the condition number |
| `c2_nist_wampler2` | overdetermined | 21 x 6 | 6 |  | 6e6 | 0.96 | 8e-16 | as `c2_nist_wampler1` |
| `c2_nist_wampler3` | overdetermined | 21 x 6 | 6 |  | 6e6 | 0.96 | 0 | as `c2_nist_wampler1` |
| `c2_nist_wampler4` | overdetermined | 21 x 6 | 6 |  | 6e6 | 0.96 | 0 | as `c2_nist_wampler1` |
| `c2_nist_wampler5` | overdetermined | 21 x 6 | 6 |  | 6e6 | 0.96 | 0 | as `c2_nist_wampler1` |
| `c2_well1033` | overdetermined | 1033 x 320 | 320 |  | 166 | 0.014 | 0 | Gravity-meter survey; sparse and overdetermined, the classical real test of least-squares programs |
| `c2_well1033_slice200` | rank deficient | 200 x 126 | 79 |  | 2e4 | 0.039 | 0 | Part of well1033 for quick runs: the first 200 rows and the columns that they touch.  Real data of incomplete rank, with rows and columns in excess |
| `c2_illc1033` | overdetermined | 1033 x 320 | 320 |  | 2e4 | 0.014 | 0 | Gravity-meter survey, worse conditioned than well1033; sparse and overdetermined, the classical real test of least-squares programs |
| `c2_illc1033_slice200` | rank deficient | 200 x 126 | 79 |  | 6e5 | 0.038 | 0 | Part of illc1033 for quick runs: the first 200 rows and the columns that they touch.  Real data of incomplete rank, with rows and columns in excess |

## 3. Linear programming and portfolio selection

| Problem | Type | Size | Rank | SVD rank | kappa | Density | Floor | Why it matters for ABS methods |
|---|---|---|---|---|---|---|---|---|
| `c3_afiro_normal_mu1e-4` | square | 27 x 27 | 27 |  | 1e14 | 0.21 | 3e-13 | Normal equations A D^2 A' dy = r of the affine step near the optimum: D^2 = X S^-1 ranges over many orders of magnitude |
| `c3_afiro_augmented_mu1e-4` | square | 78 x 78 | 78 | 77 | 7e14 | 0.042 | 2e-12 | Augmented system in (dx, dy) of the affine step near the optimum: D^2 = X S^-1 ranges over many orders of magnitude |
| `c3_afiro_normal_mu1e-8` | square | 27 x 27 | 27 | 20 | 1e22 | 0.21 | 3e-13 | as `c3_afiro_normal_mu1e-4` |
| `c3_afiro_augmented_mu1e-8` | square | 78 x 78 | 78 | 69 | 7e22 | 0.042 | 6e-9 | as `c3_afiro_augmented_mu1e-4` |
| `c3_sc50a_normal_mu1e-4` | square | 50 x 50 | 50 | 49 | 8e15 | 0.1 | 2e-13 | as `c3_afiro_normal_mu1e-4` |
| `c3_sc50a_augmented_mu1e-4` | square | 128 x 128 | 128 |  | 8e8 | 0.024 | 6e-15 | as `c3_afiro_augmented_mu1e-4` |
| `c3_sc50a_normal_mu1e-8` | square | 50 x 50 | 50 | 45 | 8e23 | 0.1 | 2e-12 | as `c3_afiro_normal_mu1e-4` |
| `c3_sc50a_augmented_mu1e-8` | square | 128 x 128 | 128 | 125 | 8e16 | 0.024 | 3e-10 | as `c3_afiro_augmented_mu1e-4` |
| `c3_adlittle_normal_mu1e-4` | square | 56 x 56 | 56 | 55 | 6e26 | 0.23 | 2e-12 | as `c3_afiro_normal_mu1e-4` |
| `c3_adlittle_augmented_mu1e-4` | square | 194 x 194 | 194 | 75 | 1e28 | 0.026 | 5e-9 | as `c3_afiro_augmented_mu1e-4` |
| `c3_adlittle_normal_mu1e-8` | square | 56 x 56 | 56 | 55 | 6e34 | 0.23 | 1e-12 | as `c3_afiro_normal_mu1e-4` |
| `c3_adlittle_augmented_mu1e-8` | square | 194 x 194 | 194 | 67 | 1e36 | 0.026 | 2e-6 | as `c3_afiro_augmented_mu1e-4` |
| `c3_blend_normal_mu1e-4` | square | 74 x 74 | 74 |  | 5e11 | 0.28 | 2e-11 | as `c3_afiro_normal_mu1e-4` |
| `c3_blend_augmented_mu1e-4` | square | 188 x 188 | 188 |  | 6e10 | 0.033 | 3e-16 | as `c3_afiro_augmented_mu1e-4` |
| `c3_blend_normal_mu1e-8` | square | 74 x 74 | 74 | 68 | 3e19 | 0.28 | 2e-11 | as `c3_afiro_normal_mu1e-4` |
| `c3_blend_augmented_mu1e-8` | square | 188 x 188 | 188 | 180 | 3e18 | 0.033 | 3e-12 | as `c3_afiro_augmented_mu1e-4` |
| `c3_share2b_normal_mu1e-4` | square | 96 x 96 | 96 | 92 | 2e16 | 0.18 | 5e-11 | as `c3_afiro_normal_mu1e-4` |
| `c3_share2b_augmented_mu1e-4` | square | 258 x 258 | 258 | 252 | 3e16 | 0.026 | 1e-13 | as `c3_afiro_augmented_mu1e-4` |
| `c3_share2b_normal_mu1e-8` | square | 96 x 96 | 96 | 86 | 2e24 | 0.18 | 8e-11 | as `c3_afiro_normal_mu1e-4` |
| `c3_share2b_augmented_mu1e-8` | square | 258 x 258 | 258 | 219 | 3e24 | 0.026 | 3e-9 | as `c3_afiro_augmented_mu1e-4` |
| `c3_brandy_normal_mu1e-4` | rank deficient | 220 x 220 | 193 | 139 | 3e22 | 0.11 | 7e-6 | Normal equations A D^2 A' dy = r of the affine step near the optimum: D^2 = X S^-1 ranges over many orders of magnitude; 27 equations of the problem are dependent |
| `c3_brandy_augmented_mu1e-4` | rank deficient | 523 x 523 | 496 | 459 | 3e21 | 0.017 | - | Augmented system in (dx, dy) of the affine step near the optimum: D^2 = X S^-1 ranges over many orders of magnitude; 27 equations of the problem are dependent |
| `c3_brandy_normal_mu1e-8` | rank deficient | 220 x 220 | 193 | 139 | 2e30 | 0.11 | 2e-6 | as `c3_brandy_normal_mu1e-4` |
| `c3_brandy_augmented_mu1e-8` | rank deficient | 523 x 523 | 496 | 426 | 3e29 | 0.017 | - | as `c3_brandy_augmented_mu1e-4` |
| `c3_markowitz_eurostoxx_w264` | incremental | 86 x 86 | 85 |  | 2e4 | 0.36 | 0 | Constraints arrive one at a time: update the solution (cost n^2) or factorize again (cost n^3)?  A.mtx is the last system; Q, C, d and x_steps hold the whole sequence; one constraint is redundant |
| `c3_markowitz_ftse_w264` | incremental | 134 x 134 | 134 |  | 4e4 | 0.37 | 0 | Constraints arrive one at a time: update the solution (cost n^2) or factorize again (cost n^3)?  A.mtx is the last system; Q, C, d and x_steps hold the whole sequence |
| `c3_markowitz_ftse_w81` | incremental | 145 x 145 | 145 |  | 5e4 | 0.32 | 0 | as `c3_markowitz_ftse_w264` |

## 4. Actuarial problems

| Problem | Type | Size | Rank | SVD rank | kappa | Density | Floor | Why it matters for ABS methods |
|---|---|---|---|---|---|---|---|---|
| `c4_apc_taylor_ashe_full` | rank deficient | 55 x 31 | 27 |  | 8.72 | 0.13 | 0 | Age-period-cohort model: 4 dependent columns, 3 from the indicators and 1 from period = age + cohort, which no constraint on the levels removes.  Integer matrix, so the rank is exact |
| `c4_apc_taylor_ashe_corner` | rank deficient | 55 x 28 | 27 |  | 24.4 | 0.13 | 0 | Age-period-cohort model: 1 from period = age + cohort, which no constraint on the levels removes.  Integer matrix, so the rank is exact |
| `c4_whittaker_normal_lambda1e2` | square | 101 x 101 | 101 |  | 552 | 0.068 | 1e-16 | Weights = exposures, from 719 to 412515 lives; normal form: the condition number is the square of the other form's |
| `c4_whittaker_lsq_lambda1e2` | overdetermined | 199 x 101 | 101 |  | 23.5 | 0.025 | 1e-16 | Weights = exposures, from 719 to 412515 lives; rectangular form (W^1/2; lambda^1/2 D): what a least-squares method should be given |
| `c4_whittaker_normal_lambda1e6` | square | 101 x 101 | 101 |  | 5e4 | 0.068 | 2e-13 | as `c4_whittaker_normal_lambda1e2` |
| `c4_whittaker_lsq_lambda1e6` | overdetermined | 199 x 101 | 101 |  | 213 | 0.025 | 6e-17 | as `c4_whittaker_lsq_lambda1e2` |
| `c4_whittaker_normal_lambda1e10` | square | 101 x 101 | 101 |  | 7e7 | 0.068 | 2e-10 | as `c4_whittaker_normal_lambda1e2` |
| `c4_whittaker_lsq_lambda1e10` | overdetermined | 199 x 101 | 101 |  | 8550 | 0.025 | 0 | as `c4_whittaker_lsq_lambda1e2` |

## 5. Discrete inverse problems and integer systems

| Problem | Type | Size | Rank | SVD rank | kappa | Density | Floor | Why it matters for ABS methods |
|---|---|---|---|---|---|---|---|---|
| `c5_baart_n16` | square | 16 x 16 | 16 | 11 | 8e18 | 1 | 33 | Fredholm equation of the first kind: exp(s cos t) on [0, pi/2] x [0, pi], solution sin t; Galerkin.  The singular values decay without a gap, so the rank found depends on the tolerance alone |
| `c5_baart_n32` | square | 32 x 32 | 32 | 11 | 2e19 | 1 | 370 | as `c5_baart_n16` |
| `c5_baart_n64` | square | 64 x 64 | 64 | 11 | 5e19 | 1 | 74 | as `c5_baart_n16` |
| `c5_baart_n128` | square | 128 x 128 | 128 | 10 | 1e20 | 1 | 290 | as `c5_baart_n16` |
| `c5_shaw_n16` | square | 16 x 16 | 16 |  | 5e11 | 1 | 3e-6 | Fredholm equation of the first kind: image restoration, solution with two humps; midpoint rule.  The singular values decay without a gap, so the rank found depends on the tolerance alone |
| `c5_shaw_n32` | square | 32 x 32 | 32 | 20 | 1e18 | 1 | 9.4 | as `c5_shaw_n16` |
| `c5_shaw_n64` | square | 64 x 64 | 64 | 20 | 9e18 | 1 | 72 | as `c5_shaw_n16` |
| `c5_shaw_n128` | square | 128 x 128 | 128 | 20 | 2e20 | 1 | 240 | as `c5_shaw_n16` |
| `c5_phillips_n16` | square | 16 x 16 | 16 |  | 1470 | 0.48 | 2e-15 | Fredholm equation of the first kind: convolution on [-6, 6]; Galerkin.  Only mildly ill conditioned.  The singular values decay without a gap, so the rank found depends on the tolerance alone |
| `c5_phillips_n32` | square | 32 x 32 | 32 |  | 3e4 | 0.46 | 2e-13 | as `c5_phillips_n16` |
| `c5_phillips_n64` | square | 64 x 64 | 64 |  | 4e5 | 0.45 | 9e-13 | as `c5_phillips_n16` |
| `c5_phillips_n128` | square | 128 x 128 | 128 |  | 7e6 | 0.44 | 4e-11 | as `c5_phillips_n16` |
| `c5_gravity_n16` | square | 16 x 16 | 16 |  | 2e4 | 1 | 1e-13 | Fredholm equation of the first kind: gravity surveying at depth 0.25, example 1; midpoint rule.  The singular values decay without a gap, so the rank found depends on the tolerance alone |
| `c5_gravity_n32` | square | 32 x 32 | 32 |  | 3e9 | 1 | 5e-8 | as `c5_gravity_n16` |
| `c5_gravity_n64` | square | 64 x 64 | 64 | 47 | 3e17 | 1 | 4 | as `c5_gravity_n16` |
| `c5_gravity_n128` | square | 128 x 128 | 128 | 47 | 2e19 | 1 | 87 | as `c5_gravity_n16` |
| `c5_int_aardal_example2` | diophantine | 3 x 6 | 3 |  | 3.61 | 0.5 | - | Small system with known solutions within bounds, (0, 2, 4, 1, 3, 5) among them |
| `c5_int_aardal_video` | diophantine | 1 x 5 | 1 |  | 1 | 1 | - | One equation from the design of video signal processors, with coefficients of very different sizes |
| `c5_int_cuww1` | diophantine | 1 x 5 | 1 |  | 1 | 1 | - | The right-hand side is the Frobenius number: integer solutions exist, but none with x >= 0 |
| `c5_int_cuww5` | diophantine | 1 x 8 | 1 |  | 1 | 1 | - | as `c5_int_cuww1` |
| `c5_int_golpar_raboky_71` | diophantine | 3 x 6 | 3 |  | 4.95 | 1 | - | Matrix of the integer ABS papers.  The right-hand side, A (1, ..., 1), is ours |
| `c5_int_permanganate_water1879` | diophantine | 7 x 7 | 7 |  | 221 | 0.41 | - | 10 Cr7N66H96C42O24 + 1176 MnO4- + 2798 H+ = 35 Cr2O7-- + 1176 Mn++ + 420 CO2 + 660 NO3- + 1879 H2O; here the coefficient of water is fixed to 1879: integer balance exists.  Negative unknowns are products |
| `c5_int_permanganate_water1` | diophantine | 7 x 7 | 7 |  | 221 | 0.41 | - | 10 Cr7N66H96C42O24 + 1176 MnO4- + 2798 H+ = 35 Cr2O7-- + 1176 Mn++ + 420 CO2 + 660 NO3- + 1879 H2O; here the coefficient of water is fixed to 1: a balance exists only with fractions.  Negative unknowns are products |
| `c5_int_perchloric_acid` | diophantine | 4 x 8 | 4 |  | 6.06 | 0.56 | - | Production of perchloric acid: several independent reactions, so the integer null space has dimension 4 once one molecule of HClO4.2H2O is fixed.  Negative unknowns are products |
| `c5_int_cutting_stock_lot1` | diophantine | 4 x 12 | 4 |  | 4.14 | 0.5 | - | Rolls of width 100, pieces of 45, 36, 31 and 14, all the maximal patterns, demand met exactly |
| `c5_int_cutting_stock_lot10` | diophantine | 4 x 12 | 4 |  | 4.14 | 0.5 | - | Rolls of width 100, pieces of 45, 36, 31 and 14, all the maximal patterns, demand met exactly; each pattern is cut in lots of 10 rolls (our addition), so no integer solution exists |
| `c5_int_cash_flow_lot1` | diophantine | 6 x 10 | 6 |  | 1.98 | 0.68 | - | Ten bonds that must pay the liabilities of six years to the cent, with whole bonds |
| `c5_int_cash_flow_lot1000` | diophantine | 6 x 10 | 6 |  | 1.98 | 0.68 | - | Ten bonds that must pay the liabilities of six years to the cent, with whole bonds; bonds are traded in lots of 1000 (our addition), so no integer solution exists |

## What to record when running a method

| Metric | Formula | Remarks |
|---|---|---|
| forward error | norm_inf(x - x*) / norm_inf(x*) | compare with the **floor** column; for the integer problems check A x = b exactly instead, because x is not unique |
| normalized residual | norm_2(A x - b) / (norm_F(A) norm_2(x) + norm_2(b)) | for the problems without exact solution (`consistent: false`) use norm_2(A'(A x - b)) / (norm_F(A) (norm_F(A) norm_2(x) + norm_2(b))), and compare norm_2(A x - b) with `residual_2_of_x_exact` |
| orthogonality of the null space (ABS) | norm_F(A H') | divide by norm_F(A) norm_F(H) to compare different problems; H is the final Abaffian, or the basis of the null space |
| rank | estimated and true | always with the tolerance used; the methods must not receive the true rank |
| time | total, and for each added constraint | median of at least 5 runs, one thread, same process for all the methods |
| memory | peak | in a separate process for each method (`resource.getrusage`, field `ru_maxrss`) |

For the incremental problems record all of these after each constraint: column k of `x_steps.mtx` is the solution after
k constraints. The baseline factorizes the whole system again at each step.

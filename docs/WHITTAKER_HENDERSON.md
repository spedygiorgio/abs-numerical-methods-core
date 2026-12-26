# ABS solvers for Whittaker-Henderson smoothing

Actuaries smooth observed death rates y, with weights w, by minimising

    sum_i w_i (y_i - theta_i)^2 + lambda ||D theta||^2 ,        that is      (W + lambda D'D) theta = W y

where D takes the differences of order q. On a table by age and year there is a penalty for each direction. The matrix is a band matrix,
symmetric and positive definite. Measured on 2026-12-24 against WH 3.0.0, the R package of G. Biessy on CRAN, which uses the band Cholesky
factorization of LAPACK.

**Answer: no advantage for ABS.** Same results; equal speed on one dimension, slower on two. The case that looked favourable, tiny weights, is
a merit of the formulation and not of the ABS methods.

## The whole package with an ABS solver inside

In a local copy of WH the factorization was replaced by the implicit LX method on a moving window, with the pivots on the
diagonal, which gives the Cholesky factor as a by-product. All the 540 checks of WH pass. Median milliseconds of a whole call of `WH()`, R with OpenBLAS:

| Data | cells | lambda given: LAPACK | ABS | lambda chosen by REML: LAPACK | ABS |
|---|---|---|---|---|---|
| insurance portfolio, mortality by age | 45 | 1.55 | 1.51 | 8.3 | 8.2 |
| France, women, 2006, by age | 100 | 1.69 | 1.59 | 12.5 | 11.7 |
| insurance portfolio, long-term care, two dimensions | 450 | 11.3 | 16.0 | 116 | 188 |
| France, women, 1967-2006, by age and year | 4000 | 310 | 498 | 2221 | 3789 |
| England and Wales, men, 1961-2011, by age and year | 5151 | 379 | 643 | 3227 | 6005 |

The ratio of the times, as the median of the single rounds, is 0.91-0.98 on one dimension and 1.4-2.3 on two, also with the BLAS distributed
with R. The fitted values differ by less than 2e-10. The populations of France and of England and Wales come from the Human Mortality Database, through the R packages
demography and StMoMo; they are not copied here.

## Tiny weights

If all the weights are multiplied by a small number k, the matrix becomes singular to rounding, and WH 3.0.0 rightly refuses it. Forming
W + lambda D'D squares the condition number. With u = lambda D theta the same fit solves

    [ W    D'        ] [theta]   [W y]
    [ D   -I/lambda  ] [  u  ] = [ 0 ]

which can be ordered as a band matrix. Relative error for q = 2, against a solution with 60 digits:

| k | WH 3.0.0 | this form, ABS band solver | this form, LAPACK LU | least squares, ABS refined |
|---|---|---|---|---|
| 1 | 3e-15 | 7e-16 | 4e-16 | 7e-17 |
| 1e-5 | 9e-11 | 2e-15 | 4e-15 | 7e-17 |
| 1e-10 | 9e-6 | 7e-16 | 3e-15 | below 1e-16 |
| 1e-15 | refused | 1e-15 | 4e-15 | 1e-16 |
| 1e-20 | refused | 2e-15 | 4e-15 | 1e-16 |

LAPACK is as accurate as ABS on the same form: the gain comes from not forming the product. We suggested this form to the author of WH.
These are extreme cases, equivalent to a huge lambda. Variances and the choice of lambda by REML were not worked out for it.

The modified copy of WH is not published: WH has the licence GPL (version 3 or later), and nothing of it is in this repository.

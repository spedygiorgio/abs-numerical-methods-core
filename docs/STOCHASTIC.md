# Linear systems with a random right-hand side (Han, Xia, Del Popolo)

Sources:

- **HXD01**, H.-S. Han, Z.-Q. Xia, A. Del Popolo, *An ABS algorithm for a class of systems of stochastic linear
  equations*, [arXiv:math/0105168](https://arxiv.org/abs/math/0105168), 2001.
- **HDX09**, the same authors, revised version, [arXiv:0901.4036](https://arxiv.org/abs/0901.4036), 2009.

| file | content |
|---|---|
| `cpp/include/absla/stochastic.hpp` | `solve_stochastic` |
| `cpp/tests/test_stochastic.cpp` | checks (in ctest) |
| `cpp/examples/stochastic_systems.cpp` | experiments; output in `docs/results/stochastic_systems.txt` |

## In short

- The method solves `A xi = eta`, with A fixed and `eta` a normal vector, and gives the **distribution** of the solution:
  mean and covariance.
- The idea of the papers is correct: with A fixed, the ABS directions are not random and everything stays normal.
- Compared with the papers we accept any covariance (they only the identity) and a random starting point.
- The choice of the ABS method changes the uncertainty of the solution. **Huang gives the minimum total variance.**
- The papers contain some errors, listed in section 3. The most important: the covariance of the example is wrong.

## 1. What the papers say

The ABS recipe is run with random vectors in place of x and b:

```
tau_i = a_i^T xi_i - eta_i,    alpha_i = tau_i / (a_i^T p_i),    xi_{i+1} = xi_i - alpha_i p_i
```

`H_i` and `p_i` depend only on A. Hence `tau_i`, `alpha_i` and `xi_i` are linear functions of `eta`, and are normal if
`eta` is. After i steps the first i equations are satisfied. The covariance is written as

```
Cov xi_{i+1} = sum_{j,k <= i} cov(alpha_j, alpha_k) p_j p_k^T
```

The papers do not say how to compute the `cov(alpha_j, alpha_k)`.

## 2. What we derived ourselves

These points are **not** in the papers.

1. **An explicit computation.** We carry forward the linear functions themselves, `xi_i = M_i xi_1 + G_i eta`, one rank-one
   update per step. At the end `xi = xi_1 - G (A xi_1 - eta)`, with G a generalised inverse of A, and
   `Cov xi = M Cov(xi_1) M^T + G Cov(eta) G^T`, with `M = I - G A`.
2. **Huang is the best choice.** When there are infinitely many solutions (rank of A smaller than n), the ABS method picks
   one. For the same constant `xi_1`, Huang has the minimum total variance, `trace(Cov xi)`, whatever the covariance of
   `eta`. The proof is in the comment of `stochastic.hpp`. Weighted Huang minimises the weighted variance.
3. **Redundant equations.** With identity covariance, the case of the papers, a system with dependent rows **never** has a
   solution: the violation of the redundant equation has variance at least 1. It can have one only if the covariance of
   `eta` is singular.
4. **Conditional distributions.** If `xi_1` has distribution `N(mu, C)` and weighted Huang with `H_1 = C` is used, the
   result is the distribution of `xi_1` conditioned on `A x = b`, and the final Abaffian is the conditional covariance. It
   is Matheron's rule, known in geostatistics ([Wilson et al. 2020](https://arxiv.org/abs/2011.04026)). Adding the
   measurement errors as unknowns gives the Bayesian estimate (Kalman filter). The result is classical; here one sees that
   it is an ABS method.
5. **The parameters must not look at x, r or b.** With conjugate gradients the direction depends on the residual, which is
   random: the solution would no longer be normal. The code rejects these methods.
6. **The open questions of HXD01.** The formula for `xi` holds for every single outcome, so mean and covariance are right
   for any distribution of `eta` with finite variance (questions 1 and 3). With random A (question 2) the problem is
   different, and the mean of the solution may not exist. It is not treated.

## 3. Errors found in the papers

Verified by redoing the computations with exact fractions.

| where | what | correct |
|---|---|---|
| HXD01, sec. 5 | `w_i = a_i` (Huang) is declared, but the printed `H_2` and `H_3` correspond to `w_i = e_i` | `w_i = e_i` |
| HXD01, sec. 5 | third component of the mean of `xi_2`: 16/15 | 14/15 |
| HXD01, sec. 5 | `E tau_2` = 1/3, `E alpha_2` = 1/63 | -29/3, -29/63 |
| HXD01, sec. 5 | final covariance: variances 0.525, 1.75, 0.538, 0.003, 1.998, 0.472 | 0.864, 1.606, 0.577, 0.003, 2.111, 0.473 |
| HXD01, sec. 6 | intervals `E alpha ± k D alpha`, where D is the variance | the standard deviation is needed (corrected in HDX09) |
| both, final section | `E alpha_i = (a_i^T xi_1 - v_i) / (a_i^T p_i)` for i >= 2 | the term `-a_i^T sum_j E(alpha_j) p_j` is missing; it is present in Prop. 4.5 |
| both, theorem on `xi_{i+1}` | `- 2 cov(xi_i, alpha_i p_i)`: the matrix is not symmetric | `- cov(xi_i, alpha_i p_i) - cov(alpha_i p_i, xi_i)` |
| HDX09, Prop. 4.4 | `cov(alpha_j p_j, alpha_k p_k) = rho p_j^T p_j p_k^T p_k D(alpha_j) D(alpha_k)` | `rho sqrt(D alpha_j D alpha_k) p_j p_k^T` |
| both, step F1 | `H_i a_i^T w_i H_i` | `H_i a_i w_i^T H_i` |

In the example of HXD01 the solution `xi_4` as a function of `eta` and its mean are **right** and coincide with ours. The
printed covariance does not satisfy `A Sigma A^T = I`: it gives 34, 1.5 and 51 on the diagonal instead of 1. HDX09 removed
the example.

## 4. Results

**Example of the paper**, 3 equations and 6 unknowns. Total variance 5.63 with the parameters used by the authors, 0.99
with Huang.

**Total variance divided by that of Huang**, random normal matrices, n = 60, median (maximum) of 101 systems:

| equations | implicit LX | LU without pivoting | random z = w |
|---|---|---|---|
| 10 | 8.7 (15) | 160 (1e6) | 190 (4e5) |
| 30 | 6.4 (15) | 110 (2e5) | 140 (3e5) |
| 50 | 3.2 (8.1) | 37 (1e5) | 47 (2e6) |
| 59 | 1.3 (6.3) | 3.8 (1e4) | 2.9 (2e4) |

The choice of the method matters most when the equations are few. With A square and nonsingular the solution is unique and
all methods give the same distribution.

**Intervals for the step length**, 100000 outcomes: with the standard deviation the frequencies are the expected ones
(0.68, 0.95, 0.997). With the 2001 formula the "99.7%" interval contains between 14% and 96% of the outcomes.

## 5. What it is for

- For whoever has an underdetermined system with uncertain data and wants to know how uncertain the chosen solution is.
- For a square nonsingular system `A^{-1} S A^{-T}` is enough, and every library computes it: there is no advantage here.
- The implementation is dense and designed for clarity, not speed.
- In C (`absp_dstochastic`) and in Python (`abspack.stochastic`) there are the two useful cases: minimum variance (Huang)
  and conditioning of a normal distribution on `A x = b`. The free choice of the ABS method remains only in C++.

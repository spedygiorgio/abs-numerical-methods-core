# Normal equations of the second kind: AAᵀx = b without forming AAᵀ

Code: `cpp/include/absla/normal_equations.hpp`. Tests: `cpp/tests/test_normal_equations.cpp` (30 checks).
Experiments: `cpp/examples/benchmark_normal_equations.cpp`, full results in `docs/results/benchmark_normal_equations.txt`.

Source: E. Spedicato, M. Bonomi, *Application of ABS methods to the primal-dual interior point method for linear
programming*, Università di Bergamo, Serie Ricerca 6 (2007), <http://hdl.handle.net/10446/295>.

## The method

With y = Aᵀx, the system splits into two systems that contain only A:

1. **Ay = b**, solved with Huang starting from zero: it gives the minimum-norm solution, which is exactly Aᵀx;
2. **Aᵀx = y**, overdetermined but compatible, solved with any ABS method.

Three variants of the second stage are implemented:

| Variant | Function | Cost of the second stage |
|---|---|---|
| as in the paper: Huang also on Aᵀx = y | `SecondStage::Huang` | O(m²n) |
| paper, case A = BD⁻¹: basis of Bᵀ computed only once | `ScaledNormalEquations::solve_fixed_basis` | O(m²) |
| **ours (default)**: reuse of the Huang coefficients of the first stage, A = LQᵀ, hence Lᵀx = t | `SecondStage::ReuseFactors`, `ScaledNormalEquations::solve` | O(m²) |

The third variant is, in classical terms, an LQ factorisation of A obtained with reorthogonalised Gram-Schmidt: x is the
vector of Lagrange multipliers of min ‖y‖ subject to Ay = b.

## Comparison with the tables of the paper (n = 200)

R1 is the residual of Huang applied directly to AAᵀ, R2 that of the extended system. The paper does not say how R2 is
measured. We measured separately:

* the residual of the original problem, ‖A(Aᵀx) − b‖;
* the residual of the second stage, ‖Aᵀx − y‖.

**Table 1, Micchelli matrix**

| m | R1 paper | R1 ours | R2 paper | ours ‖Aᵀx − y‖ | ours ‖A(Aᵀx) − b‖ |
|---|---|---|---|---|---|
| 50 | 1.7e-7 | 1.5e-7 | 4e-11 | 3.1e-11 | 2.6e-7 |
| 100 | 4.8e-7 | 3.6e-7 | 6.2e-11 | 4.8e-11 | 5.0e-7 |
| 150 | 7.7e-7 | 6.2e-7 | 1.4e-10 | 7.0e-11 | 5.7e-7 |
| 198 | 1.3e-6 | 9.6e-7 | 1e-10 | 1.3e-10 | 1.3e-6 |

(our columns: variant of the paper; the errors E1 and E2 also have the same order of magnitude)

**What follows from it.** The R2 values of the paper coincide, up to a factor 2, with ‖Aᵀx − y‖, not with the residual of
AAᵀx = b. They cannot be the latter: for m = 50 one has ‖b‖ = 6e8, and rounding b alone in double precision is worth up to
7e-8. It is therefore very likely (not certain: the original code is not available) that the columns R1 and R2 measure two
different quantities. Measuring the same residual for both methods, **the four orders of advantage of table 1 disappear**.

**Table 2 (Householder, scale 10 and 0.1).** Same conclusion: all methods have the same relative residual, between 1e-15
and 1e-14.

**Table 3 (Householder, scale 10⁵ and 10⁻⁵).** The paper reports R1 ≈ 5e10 for m ≥ 100, hence the "sixteen orders". In our
tests ‖b‖ is 5e10 - 1e11: a residual that large means that the computation had failed, not that it was imprecise. Our
modified Huang on AAᵀ, which skips the numerically dependent rows, reaches about 1e-4, like the extended system.
The paper does not specify the Householder vector or the tolerance: we used u = (1,…,1)/√n, so the comparisons of tables
2 and 3 hold only as orders of magnitude.

## Where the method really helps

* **It does not break down.** When cond(A) exceeds about 1e8, AAᵀ is numerically singular and Cholesky, the usual method in
  interior point codes, stops. This happened throughout table 3 for m ≥ 50 and in 21 runs out of 21 in table 4b for
  k ≥ 4. The ABS method always reaches the end.
* **With a loose tolerance it gives a small residual even in the extreme cases.** With `dep_tol = 1e-6` the nearly
  dependent rows are discarded and in table 4b the relative residual stays below 1e-13 up to k = 8. With the default
  tolerance x becomes huge and the residual worsens (5e-12 for k = 5, 4e-8 for k = 6, 0.2 for k = 8).

## Limits

* **The error on x does not improve** with respect to Cholesky as long as Cholesky works: it depends on cond(A)² for any
  method, because rounding b already moves the exact solution by that amount.
* **It is slower**: about 2.5 times Cholesky (400 × 1200: 173 ms against 69 ms, scalar code in both cases). The variant of
  the paper is about 7 times slower than Cholesky.
* With sparse matrices the first stage fills Q: there is no sparse version yet.
* The reuse of the basis of Bᵀ proposed in the paper works, but reusing the factors of the first stage costs the same and
  gives a residual about ten times smaller.
* Here the scalings are simulated. The test inside a real interior point algorithm is in `INTERIOR_POINT_LP.md`.

# ABS methods inside an interior point algorithm for linear programming

Code: `cpp/include/absla/linear_programming.hpp` (algorithm) and `mps.hpp` (reading MPS files).
Tests: `cpp/tests/test_lp.cpp` (30 checks). Experiments: `cpp/examples/benchmark_lp.cpp`; full results in
`docs/results/benchmark_lp.txt`.

Spedicato and Bonomi (2007) proposed ABS methods for the linear systems of the interior point method, but tested them only
on isolated matrices. Here the **same** algorithm (Mehrotra's predictor-corrector) runs with five different linear
solvers, so that only the effect of the linear algebra is seen.

## The solvers

At every step one solves A D² Aᵀ dy = rp + A D² h, with D diagonal and more and more unbalanced.

| Name | What it does |
|---|---|
| Cholesky | factorises A D² Aᵀ, stops if a pivot is not positive |
| Chol. patched | as above, but skips tiny pivots (classical remedy, LIPSOL and PCx) |
| Chol. refined | patched, plus two steps of iterative refinement: it is the right competitor |
| ABS normal | Huang on A D, then the normal equations as in `NORMAL_EQUATIONS.md` |
| **ABS Huang** | Huang on A D **starting from −v** instead of from zero, with v = D h |

The last one does not come from the paper, it is our own extension. The direction sought is the solution of
(A D) q = rp closest to −v, that is exactly what Huang computes if it starts from −v: q = −Hv + Qt, where H is the final
Abaffian. In this way no product that squares the condition number is ever formed. In classical terms it is equivalent to
using a QR factorisation of D Aᵀ in the interior point method, an idea known in numerical linear algebra.

## Results on 14 Netlib problems

Tolerance 1e-8. The problems are those distributed with HiGHS; all the optimal values found coincide with those of HiGHS.

| Solver | Solved | Notes |
|---|---|---|
| Cholesky | 9 of 14 | breaks down on etamacro, standgub, shell, 25fv47 (at once) and perold (iteration 25) |
| Chol. patched | 13 of 14 | perold missing |
| Chol. refined | 13 of 14 | perold missing |
| ABS normal | 13 of 14 | perold missing |
| **ABS Huang** | **14 of 14** | perold in 28 iterations |

* **On the 13 "easy" problems there is no advantage**: same iterations, same result. Pushing to the limit of precision,
  Cholesky with refinement and ABS Huang both go below 1e-12, with no fixed winner.
* **perold is the interesting case.** With the basic settings the other versions stop at an error of 4e-5. We tried
  patched Cholesky with 10 other combinations of threshold, step and scaling: it converges in 2 cases out of 10, both with
  a shorter step (0.9 instead of 0.995). ABS Huang converges in all 3 variants tried. So Cholesky can make it, but needs
  tuning; ABS Huang does not.

## Nearly dependent constraints

Random 30 × 80 LPs with known solution, in which half of the constraints differ from the previous one only by a relative
amount δ. Worst of 9 cases: smallest error reached (and, in parentheses, relative error on x).

| δ | Chol. refined | ABS normal | ABS Huang |
|---|---|---|---|
| 1 | 2e-16 (1e-13) | 2e-13 (2e-13) | 3e-16 (4e-14) |
| 1e-4 | 6e-15 (1e-8) | 5e-10 (5e-10) | 6e-16 (2e-10) |
| 1e-6 | **9e-3 (5e-1)** | 1e-7 (7e-8) | 8e-16 (3e-8) |
| 1e-8 | **1 (3e4)** | 1e-6 (1e-5) | 9e-16 (6e-7) |
| 1e-10 | **6e-4 (4)** | 3e-4 (9e-4) | 7e-16 (2e-4) |
| 1e-12 | 8e-8 (8) | 5e-3 (2e-2) | 2e-4 (5e-1) |

Here the advantage is clear: from δ = 1e-6 down Cholesky loses the solution even with refinement, ABS Huang finds it down to
1e-10. At 1e-12 even ABS is no longer enough.

## Limits

* **Time**: ABS costs 2-3 times Cholesky per iteration (25fv47: 1.75 s against 0.65 s), with dense code in both cases.
* **Dense code**: real solvers exploit sparsity and are enormously faster. Huang fills Q, so the method does not extend well
  to large sparse problems.
* **A single real problem** distinguishes the methods: it is an indication, not a proof. Other hard Netlib problems
  (pilot, greenbea, d2q06c) should be tried with faster code.
* Free variables are split into two nonnegative ones, a simple choice that worsens the conditioning and may weigh exactly
  on perold.
* Infeasible or unbounded problems are recognised only after the method stalls, by solving a system of inequalities
  (`linear_inequalities.hpp`), which also gives the proof. It is dense code: on large problems it can cost more than the
  iterations; it is switched off with `LpOptions::diagnose = false`.

## Possible use

Not as a replacement for Cholesky, but as a **fallback**: Cholesky is used while the error decreases, and one switches to
ABS Huang in the last iterations if Cholesky breaks down. This holds for small or medium problems, or with nearly
dependent constraints.

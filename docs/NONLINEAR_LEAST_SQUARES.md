# Nonlinear least squares with the orthogonally scaled subclass

Problem: minimise `F(x) = f(x)^T f(x)`, with `f: R^n -> R^m`, usually `m >= n`.

Code: `cpp/include/absla/nonlinear_least_squares.hpp`, automatic derivatives in `forward_ad.hpp`,
test problems in `nonlinear_ls_problems.hpp`, test `cpp/tests/test_nonlinear_least_squares.cpp`
(66 checks), benchmark `cpp/examples/benchmark_nonlinear_ls.cpp` (output in
`docs/results/benchmark_nonlinear_ls.txt`).

## In short

- The "predicted" ABS method costs per iteration as much as Gauss-Newton: one evaluation of f and one Jacobian. When the
  residual at the minimum is large it converges in fewer iterations: in the random problems with n = 10 the median work
  falls from 298 to 188 and from 1193 to 650 evaluations.
- With a zero or small residual there is no advantage. On the 23 classical problems of Moré, Garbow and Hillstrom the
  work is on average 6% more than Levenberg-Marquardt.
- Without damping the cheapest ABS variants are less robust than Gauss-Newton (14 and 13 problems solved against 16).
  With damping all the methods solve 23 out of 23.

## Sources, and what we derived ourselves

The method is due to Z. Huang (*A class of ABS methods for nonlinear least squares problems*, 1992) and to Spedicato and
Huang (*An orthogonally scaled ABS method for nonlinear least squares problems*, Optim. Methods Softw. 1, 1992, 233-242),
with experiments by S. Giudici (thesis, Bergamo 1993). This code was first written without these texts, from the
definition of the class and from the paragraph that summarises them in Spedicato-Xia (NATO ASI 434, 1994, chapter 11, section 6).
The paragraph says that:

1. the subclass applies to overdetermined nonlinear systems and converges locally to a minimum of `f^T f`;
2. convergence is Q-linear if `F(x*) > 0`, Q-quadratic if `F(x*) = 0`;
3. Spedicato-Huang modifies the implicit QR, reducing its cost;
4. according to Giudici the method is very fast when it converges, and usually beats pure Gauss-Newton.

**Comparison with Spedicato-Huang 1992**, which we have since 2026-12-24:

- Their Algorithm QR-LSQ is our variant `Columns` without damping. The test writes it as in the paper and compares the points iterate by
  iterate: they differ by less than 1e-12.
- They use the classical Gram-Schmidt process and advise the modified or reorthogonalised one for accuracy. Ours is the modified one, repeated.
- Their Theorems 3.1 and 3.2 agree with the tests: Q-quadratic convergence with zero residual, Q-linear with a small one.
- `Predicted`, which is our default and saves n - 1 evaluations of f per iteration, `Refreshed`, the condition for local convergence, the
  damping and the term S are not in the paper: they are our derivations.
- The paper has no numerical experiments that we could repeat.

Huang's report and Giudici's thesis are still missing.

## The method

Gauss-Newton computes f and the Jacobian J at `x_k` and solves a linear least-squares problem. The implicit QR algorithm
solves it in n steps, one per direction `p_i`, with `v_i = J p_i`. The nonlinear ABS version does not wait for the end of
the n steps: after step i the point `y_{i+1}` is already better than `x_k`, and the derivatives are computed there.

    p_i = H_i^T e_i,   v_i = J(y_i) p_i,   alpha_i = v_i^T f(y_i) / v_i^T v_i,
    y_{i+1} = y_i - alpha_i p_i,   H_{i+1} = ABS update with u_i = J(y_i)^T v_i

`p_i` has nonzero entries only in the first i positions. So column i of J is needed for the first time at step i, and it
is enough to compute it once, at `y_i`. Hence the variants:

| variant | where the derivatives are computed | directional derivatives | evaluations of f |
|---|---|---|---|
| `Frozen` | all at `x_k` (= Gauss-Newton) | n | 1 |
| `Predicted` (default) | column i at `y_i`; f predicted by the linear model | n | 1 |
| `Columns` (QR-LSQ of 1992) | column i at `y_i`; f computed at `y_i` | n | n |
| `Refreshed` | as above, plus the exact `J(y_i) p_i` | 2n - 1 | n |
| `Full` | all of J at every `y_i` (the literal definition) | n² | n |

**Damping.** Levenberg-Marquardt is Gauss-Newton on the extended vector `(f(y); sqrt(lambda) D (y - x_k))`. The same
extended vector can be given to the ABS sweep: the stationary points do not change, and with large lambda the sweep
becomes a short descent step. `Frozen` with damping is therefore Levenberg-Marquardt, and the comparison uses the same code
for all.

## Why it does better with a large residual

Let `S = sum f_i Hess f_i` at the minimum, `P^T J^T J P = D` diagonal, `T = P^T S P = L + E + L^T`. To first order, for the
error `e = P c`:

    Gauss-Newton:       D c_new = -T c                    (Jacobi-type iteration)
    Full, Refreshed:    (D + L) c_new = -(E + L^T) c      (Gauss-Seidel-type iteration)

At a proper minimum (`J^T J + S` positive definite), by the Householder-John theorem the ABS sweep converges locally if

    p_i^T S p_i < ||J p_i||²     for every i.

Gauss-Newton requires the whole matrix `D - T` to be positive definite, a stronger condition. So **where Gauss-Newton
converges locally, `Full` and `Refreshed` converge too**, but not the other way round. Example in the tests: J = I, S with
all entries 0.6. Gauss-Newton moves away from the minimum (factor 1.2 per iteration), ABS reaches it (factor 0.6).

For `Columns` and `Predicted` the matrix is a little different and the theorem does not hold in general. The function
`local_iteration_matrix` computes them all, and the tests confirm that they agree with the measured derivative of a sweep
(differences around 1e-10).

## Results

"Work" = evaluations of f + directional derivatives.

**Random minima, local convergence** (500 cases per row; "size" = ||S|| / ||J^T J||):

| n | size of S | attracted: Gauss-Newton | attracted: Predicted, Columns | attracted: Refreshed |
|---|---|---|---|---|
| 5 | 0.1 | 95% | 97% | 99% |
| 5 | 0.3 | 47% | 81% | 91% |
| 10 | 0.1 | 96% | 99% | 100% |
| 10 | 0.3 | 11% | 89% | 98% |

**The same problems solved to the end, with damping** (medians, iterations and work):

| n | size of S | Levenberg-Marquardt | ABS predicted | predicted costs less |
|---|---|---|---|---|
| 5 | 0 | 4 (25) | 4 (25) | never (tie) |
| 5 | 0.3 | 52 (289) | 36 (217) | 83% of the cases |
| 10 | 0.1 | 28 (298) | 17 (188) | 94% |
| 10 | 0.3 | 127 (1193) | 59 (650) | 96% |

These problems are built on purpose for the theory and start near the minimum: they show the effect, not how often it is
met in practice.

**Moré-Garbow-Hillstrom, 23 problems** (geometric mean of the ratio to Levenberg-Marquardt):

| damped method | solved from x0 | solved from x0, 10 x0, 100 x0 | iterations | work |
|---|---|---|---|---|
| Levenberg-Marquardt | 23/23 | 46/63 | 1 | 1 |
| ABS predicted | 23/23 | 47/63 | 0.86 | 1.06 |
| ABS columns | 23/23 | 47/63 | 0.93 | 1.76 |
| ABS refreshed | 23/23 | 47/63 | 0.91 | 2.32 |

Iterations and work refer to x0. Predicted takes fewer iterations but not less work, because after a rejected step
Levenberg-Marquardt reuses the Jacobian, while ABS must compute its columns again. The largest gain is on Brown-Dennis,
which has a large residual: 274 iterations against 125 (work 991 against 626).

**Pure methods, without damping, from x0**: Gauss-Newton 16/23, predicted 14, columns 13, refreshed 16, full 17. On the
problems solved by all of the first four, ABS does not take fewer iterations on average. Giudici's statement that ABS
usually beats pure Gauss-Newton **is not confirmed** on these problems. We do not know which problems and which variant
were used.

**Time**: on a fit of 20 Gaussian peaks (60 parameters, 1000 data) 1.9 s against 2.0 for Levenberg-Marquardt; with 10
peaks 0.25 against 0.14. There is no stable winner.

## Use

    auto P = absla::make_least_squares_problem(m, n, [=](const auto* x, auto* r) {
        for (int i = 0; i < m; ++i) r[i] = x[0] * exp(-x[1] * t[i]) - y[i];
    });
    auto res = absla::solve_nonlinear_least_squares(P, x0);   // res.x, res.F, res.converged

The derivatives are automatic. Alternatively `f` and `jvp` can be supplied by hand. Without `jvp` finite differences are
used, and then `Predicted` behaves like `Columns`: it costs about twice as much as Levenberg-Marquardt per iteration, and
`LsSweep::Frozen` is preferable.

## Learning the neglected term S

With a large residual the slowness comes from S, which none of the variants takes into account. With
`opt.second_order = true` a symmetric matrix B approximating S is learnt from the columns of J in two successive sweeps,
as in structured quasi-Newton methods (Dennis-Gay-Welsch 1981). It applies to `Predicted` and to `Frozen` (that is,
Levenberg-Marquardt).

In ABS every column has its own point, so there is one condition for each row of B (our construction):

    e_k^T B d_k = (a_k(new point) - a_k(old point))^T f

The vectors `p_i` become conjugate with respect to `V^T V + B`. If B = S, the linear term of the error vanishes: the tests
verify it. B is used only as long as it predicts the change of F better than the model without B.

| problems | Levenberg-Marquardt | with S | ABS predicted | with S |
|---|---|---|---|---|
| random, n = 5, S 0.1 (median work) | 115 | 55 | 85 | 55 |
| random, n = 5, S 0.3 | 302 | 80 | 223 | 85 |
| random, n = 10, S 0.1 | 287 | 122 | 188 | 122 |
| random, n = 10, S 0.3 | 1331 | 249 | 760 | 243 |
| Moré-Garbow-Hillstrom, 44 starts: iterations | 1 | 0.89 | 0.88 | 0.83 |
| the same: work | 1 | 0.86 | 1.10 | 1.06 |

Without a residual (S = 0) nothing changes. On single problems it can be worse: Freudenstein-Roth goes from 17 to 30
iterations, Osborne 1 from 26 to 38. This is why the option is off unless it is asked for.

With S learnt, **the advantage of ABS over Levenberg-Marquardt with a large residual disappears**: the two methods cost
the same. Predicted ABS softens the effect of S without knowing it; a method that learns S no longer needs that help.

## The order of the variables

Column 1 uses the old point and column n the newest one, so the order changes the local speed. Medians of the error
factor per sweep (60 random minima, S 0.1; "different scales": columns of J of very different size):

| n, columns of J, variant | given | small J first | large J first | random | best | worst |
|---|---|---|---|---|---|---|
| 5, similar, predicted | 0.30 | 0.31 | 0.30 | 0.29 | 0.22 | 0.37 |
| 5, different scales, predicted | 0.69 | 0.72 | 0.64 | 0.70 | 0.57 | 0.87 |
| 10, different scales, predicted | 0.99 | 1.28 | 1.00 | 1.03 | 0.71 | 1.98 |
| 10, different scales, refreshed | 0.90 | 0.78 | 0.92 | 0.89 | 0.67 | 1.33 |

Between the best and the worst order there is a factor of 1.4 to 3, but no simple rule finds the good one: ordering by the
size of the columns of J helps little, and in opposite directions for `Predicted` and `Refreshed`. On the
Moré-Garbow-Hillstrom problems "large J first" does 10% more work. So there is no option: whoever knows a better order can
permute the variables. The tables come from parts 6 and 7 of `benchmark_nonlinear_ls`.

## Limits and open points

- If J loses rank the dependent direction is skipped: the solution is not of minimum norm.
- Possible developments: a sparse version, constraints.
- `second_order` keeps an n x n matrix and the columns of two sweeps: about twice the memory.
- To be found, for the experiments: Giudici-Vespucci 1993 (report DMSIA 24/93), Bodon-Luksan-Spedicato 2001 (27/2001) and Huang 1992 (3/92);
  see `papers/WISHLIST.md`.

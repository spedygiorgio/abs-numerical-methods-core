# Nonlinear ABS: damped step, order of the equations, difference versions

Code: `cpp/include/absla/nonlinear_robust.hpp` (damping, reordering, fallback step),
`nonlinear_quasi_newton.hpp` (the same safeguards for the quasi-Newton methods N7-N11 and Broyden),
`nonlinear_difference.hpp` (algorithms N4-N6), `nonlinear_hard_problems.hpp` (the 14 MINPACK problems).
Tests: `test_nonlinear_robust` (35 checks), `test_nonlinear_difference` (35),
`test_nonlinear_quasi_newton` (31). Benchmarks:
`benchmark_nonlinear_robust`, `compare_minpack.py`; output in
`docs/results/benchmark_nonlinear_robust.txt`.

## In short

- From difficult starting points the implicit LU (Brown) solves **479 cases out of 600** instead of 337, modified
  Huang 477 instead of 366. Newton, with the same safeguards, solves 454; MINPACK (`hybrj`) 395.
- If the user writes the equations in an arbitrary order, the pure method falls to 245; with the automatic
  reordering 478 remain.
- It is not a uniform advantage: on the Watson problems, which are very ill-conditioned, Newton is clearly better
  (58 cases out of 60 against 11-14).
- The difference versions use about half the evaluations of F of Newton; with the multistep form, on regular
  problems, from a quarter to a little over a third.
- The quasi-Newton ABS methods with the safeguards solve 442 to 507 cases out of 600, against 90-122 without. The
  best, N11, beats safeguarded Broyden (447) and MINPACK (395), and in the median computes a single Jacobian.

## What comes from the sources and what is ours

- N4, N5, N6: from the survey of Galántai and Spedicato (2007, <https://hdl.handle.net/10446/329>, section 5.2).
  We do not have the original papers of Schmidt-Hoyer and of Jeney.
- Reordering: the survey cites Li, Deng, Wang (DMSIA report 96/12, Bergamo 1996) without describing the algorithm.
  **We do not have that report**: the measure and the rules here are ours and may differ from theirs.
- Damping: the survey does not discuss it. The construction is ours, with classical tools (Armijo rule, Newton path,
  Levenberg-Marquardt). It has not been checked by an expert.

## 1. Damped step

The usual line search tries the points x + tau s on the segment of the sweep. For Newton this always works; for an
ABS sweep it does not, because the rows are evaluated at points far from x and s may not be a descent direction.
Test 3 shows a case: the trigonometric system n = 2 from (0.5, -0.4), where no tau reduces ||F||.

The remedy is to damp **inside** the sweep: equation i is asked to shrink to (1 - lambda) times its initial value,
instead of to zero,

```
y_{i+1} = y_i - ( f_i(y_i) - (1 - lambda) f_i(x) ) / (p_i^T a_i) * p_i
```

that is, the ordinary sweep is applied to the system F(y) - (1 - lambda) F(x) = 0. For small lambda the step is
lambda s_Newton + O(lambda^2) (measured order 2.00 for the four methods), so if the Jacobian at x is not singular a
small enough lambda always reduces ||F||.

Every new lambda, however, needs new gradients. The default variant (`Damping::FrozenRows`) tries a few points on the
segment and, if it fails, repeats the sweep **once** with the rows frozen at x: this is linear ABS applied to the
Newton system, descent is guaranteed and the rest of the search costs only values of F. `Damping::Sweep` uses lambda;
it is a little less robust but keeps the reduced count of derivatives (`ReducedFiniteDifference`).

If neither reduces ||F|| (nearly singular Jacobian) a Levenberg-Marquardt step is taken. If also J^T F = 0 the solver
declares `LocalMinimum`: a minimum of ||F|| that is not a solution.

## 2. Order of the equations

A linear equation, once solved, stays solved for the whole sweep; a nonlinear one is spoiled by the following steps.
So it pays to treat the most linear equations first. The measure used,

```
nu_i = |f_i(x+d) - 2 f_i(x) + f_i(x-d)| / |f_i(x+d) - f_i(x-d)|
```

costs 4 evaluations of F in all (two vectors d), no derivative, is 0 for linear equations and does not depend on the
scale. It is computed once, at the starting point. `permuted_system()` allows any order to be used with all the
solvers of the library.

Example: Brown almost-linear n = 10 with the product equation put first. The pure methods fail; with reordering Huang
converges in 4 iterations and the implicit LU in 7, as if it were already last.

## 3. Results

**600 random starting points** (20 problems x 30 points, ||F|| <= 1e-10, at most 200 iterations). "Shuffled" =
equations in random order.

| | modified Huang | | implicit LU | | Newton |
|---|---|---|---|---|---|
| | given | shuffled | given | shuffled | |
| pure method | 366 | 269 | 337 | 245 | 341 |
| + halving (math/0106029) | 384 | 301 | 335 | 294 | 401 |
| damped sweep | 415 | 374 | 411 | 388 | 380 |
| damped sweep + LM | 438 | 407 | 434 | 424 | |
| frozen rows + LM | 484 | 426 | 474 | 443 | 454 |
| + reordering (default) | 477 | 475 | 479 | 478 | |

MINPACK `hybrj` from the same points: 395. For Newton "damped sweep" is the classical damped Newton.

- Reordering **does not improve** the order given by the test problems (477 against 484, 479 against 474), which is
  already good. It is needed when the order is arbitrary. It costs the 4 evaluations of F and, in the median, about 20%
  more work on the easy cases (101 against 85 equivalent evaluations for the implicit LU).
- The defaults were chosen on another sample (seed 1); the table uses seed 2.

**Classical MINPACK experiment** (x0, 10 x0, 100 x0: 56 cases): Huang from 40 to 50, implicit LU from 35 to 48, Newton
from 31 to 44, MINPACK 40. With the equations in reverse order: Huang from 28 to 50, implicit LU from 24 to 48.

**Where it wins and where it loses** (cases solved out of 30, seed 2):

| problem | Huang | implicit LU | safeguarded Newton | MINPACK |
|---|---|---|---|---|
| Brown n = 30 / 40 | 30 / 28 | 30 / 28 | 17 / 16 | 21 / 20 |
| Chebyquad n = 6 / 7 / 9 | 23 / 22 / 17 | 29 / 28 / 18 | 16 / 17 / 3 | 7 / 4 / 0 |
| Wood | 30 | 27 | 23 | 14 |
| Watson n = 6 / 9 | 13 / 1 | 9 / 2 | 30 / 28 | 27 / 17 |
| Trigonometric n = 10 | 6 | 1 | 7 | 5 |
| Broyden tridiagonal n = 10 | 11 | 10 | 11 | 12 |

On Watson the ABS methods advance with very small steps. We tried comparing every poor ABS step with the Newton step
and keeping the better one: no gain, variant removed. The practical advice is to retry with `NonlinearMethod::Newton`
when an ABS method stops, and vice versa.

The comparison with MINPACK is about robustness only: `hybrj` computes far fewer Jacobians (it updates them with
Broyden) and costs less on the easy cases.

## 4. Difference versions (N4-N6)

At step k only the derivatives of f_k along the rows of H_k not yet annihilated are needed: m(m+1)/2 differences per
sweep instead of m^2. Three choices: `ImplicitLU` (Brown), `Householder` (Brent, in N4), `Projection` (z = w = a_k in
N5). The tests compare every method with a literal transcription of N4 and N5.

Evaluations of F to reach 1e-10:

| problem | difference Newton | LU, t = 0 | LU, t = 1 | LU, t = 3 |
|---|---|---|---|---|
| Broyden tridiagonal n = 50 | 261 | 138.5 | 86.5 | 62 |
| Broyden banded n = 50 | 313 | 166 | 115 | 92.5 |
| Discrete integral n = 50 | 157 | 83.5 | 58 | 62 |
| Brown almost-linear n = 20 | stalls | 101 | 68.5 | 63 |

- The measured order is 2.03, 3.07, 4.11 for t = 0, 1, 2 (theory: t + 2). With a large constant h it falls to 1, as the
  theory says.
- The rules of the survey for the step h (`||F||`, `||x_i - x_{i-1}||^2`) give no advantage in double precision over the
  fixed step sqrt(eps). They help when the values of f are imprecise: with f in single precision, h = ||F|| needs 4-5
  iterations against 9-11. If the precision of f is known it is enough to declare it (`noise`).
- They are local methods: on the trigonometric system n = 10 only the LU with t = 0 converges. For the difficult cases
  there is `solve_nonlinear_robust` with `Derivatives::ReducedFiniteDifference`.

## 5. Quasi-Newton with safeguards

`solve_quasi_newton_robust` applies the safeguards of section 1 to the methods N7-N11 and to Broyden
(`nonlinear_multistep.hpp`). At each iteration:

1. sweep with the updated matrix, then the step with the Armijo rule;
2. if no step is accepted and the matrix is not the Jacobian at the point, the Jacobian is computed again and the step
   retried;
3. if that is not enough, sweep with F at a fixed point (Newton), then Levenberg-Marquardt.

||F|| never increases. With `poor_steps = 2` the Jacobian is also computed again after two consecutive steps that do not
halve ||F||, as in Powell's idea used by `hybrj`. The construction is ours.

Cases solved from the same 600 points of section 3, equations given / shuffled:

| | N8 | N10 | N9 | N11 | Broyden |
|---|---|---|---|---|---|
| without safeguards | 96 / 99 | 90 / 88 | 122 / 114 | 114 / 105 | 198 / 200 |
| damped step, new Jacobian | 426 / 442 | 443 / 447 | 507 / 461 | 510 / 452 | 449 / 449 |
| + poor steps | 438 / 439 | 444 / 450 | 509 / 460 | 511 / 458 | 447 / 446 |
| + reordering (default) | 442 / 441 | 447 / 447 | 492 / 492 | 507 / 507 | |

- The QR forms (N9, N11) are more robust than those with the inverse (N8, N10), which do about as well as Broyden.
- Reordering costs a few cases if the given order is good (509 and 492 for N9) and recovers more if it is arbitrary
  (460 and 492).
- Work in the median, on the cases solved by all the variants (so easy ones): 27 equivalent evaluations of F for N8, 33
  for N9, 35 for N11, plus 4 for the reordering; a single Jacobian. Here the safeguards cost almost nothing.
- The poor-steps rule does not clearly increase the cases solved; on the tuning sample (seed 1) it reduces the work by
  5-9%.
- Correction: a point where F is not defined (NaN) could be returned as a solution by the methods without safeguards.
  Now it is rejected. Because of this N8 in `NONLINEAR_MULTISTEP.md` goes from 16 to 15 cases out of 28; the other
  published results do not change.

## Not done

- Comparison with the report of Li, Deng, Wang (1996), if it is found.
- Truncated versions (Deng-Chen 1990, Chen-Deng-Spedicato 2000): the survey cites them without describing them.
- `nonlinear_difference.hpp` does not exploit the zeros of H in the implicit LU: the algebra costs about m^3 instead of
  m^3/3.

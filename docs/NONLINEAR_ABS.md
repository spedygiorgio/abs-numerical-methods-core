# Nonlinear ABS: implementation and comparison with Newton

Code: `cpp/include/absla/nonlinear.hpp` (methods), `cpp/include/absla/nonlinear_problems.hpp` (test functions),
`cpp/tests/test_nonlinear.cpp` (35 checks, in ctest), `cpp/examples/benchmark_nonlinear.cpp` (tables; output in
`docs/results/benchmark_nonlinear.txt`).

## Sources

- Abaffy, Galántai, Spedicato, *The local convergence of ABS methods for nonlinear algebraic equations*, Numer. Math. 51
  (1987) [NM87]: definition of the class and local quadratic convergence.
- Bodon, Del Popolo, Lukšan, Spedicato, arXiv math/0106029 (in `papers/`): description of the Fortran 77 codes
  nl-huang1, nl-huang2, nl-ilu, of the stopping criteria, of the halving line search and of the numerical tables. The
  Fortran sources are not in the paper: this is a rewrite from the published description.
- The Galántai-Spedicato survey (2007) had not been read in this first phase; multistep and quasi-Newton methods were
  added later, see `NONLINEAR_MULTISTEP.md`.

## The idea

Newton evaluates all the rows of the Jacobian and all the components of F at the same point x_k. Nonlinear ABS solves
the equations one at a time and evaluates row i and f_i at the **current** point y_i, which already satisfies the first
i-1 (linearised) equations:

```
y_1 = x_k, H_1 = I
for i = 1..n:  a_i = grad f_i(y_i),  p_i = H_i^T z_i
               y_{i+1} = y_i - f_i(y_i)/(p_i^T a_i) p_i
               H_{i+1} = H_i - H_i a_i p_i^T/(p_i^T a_i)
x_{k+1} = y_{n+1}
```

It is a "Gauss-Seidel" Newton: new information is used as soon as it is available. A major iteration costs n evaluations
of components and n gradient rows, like a Newton step.

## What is in the library

| method | corresponds to | multiplications per sweep (measured) |
|---|---|---|
| `Huang` | nl-huang1, z_i = a_i, explicit symmetric H | ~1.5 n^3 (paper: 3/2 n^3) |
| `ModifiedHuang` | nl-huang1, reprojected direction | ~2.5 n^3 (paper: 5/2 n^3) |
| `HuangOrthonormal` | Brent type: H_i = Q_i Q_i^T with an orthonormal basis | ~2 n^3 |
| `ImplicitLU` | nl-ilu / Brown's method, column pivoting, compact H | ~n^3/3 (paper: n^3/3) |
| `Newton` | reference: whole Jacobian at x_k, LU with partial pivoting | ~n^3/3 |

Options:
- `Derivatives::Analytic | FiniteDifference | ReducedFiniteDifference`. The third computes only the derivatives the method
  really uses: H_i a_i needs the derivatives of f_i along the n-i+1 directions that span the range of H_i^T, hence
  **n(n+1)/2 derivatives per sweep instead of n^2** (the historical advantage of the methods of Brown and Brent).
  Available for `ImplicitLU` and `HuangOrthonormal`.
- `RowPoint::Moving` (true ABS) or `RowPoint::Frozen` (rows at x_k: the sweep becomes a linear ABS solution of the Newton
  system, and the iterates coincide with Newton's).
- Dependent rows skipped (y_{i+1} = y_i) as in the Fortran codes; the four stopping criteria of the paper (residual, small
  step "(x)", no progress "(o)", itmax); optional halving line search.
- Statistics: iterations, component evaluations, scalar derivatives obtained, estimated multiplications, time, history of
  ||F||_inf and estimate of the order of convergence (`estimated_order`).

## What the tests verify

1. Rows frozen at x_k: the iterates of the four ABS methods coincide with Newton (2e-16).
2. Huang, modified Huang and orthonormal Huang give the same iterates (1e-14).
3. On an affine system one sweep is an exact solution.
4. Quadratic convergence (estimated order 1.92-1.96) for Huang, Brent, Brown and Newton.
5. Extended Rosenbrock: all the ABS methods converge in **1 sweep** (as in the tables of the paper), Newton in 2.
6. Reduced finite differences: exactly n(n+1)/2 derivatives per sweep (210 for n = 20 against Newton's 400), with the same
   convergence as the analytic version.
7. Consistent system with a singular Jacobian: the ABS methods skip the dependent row and converge, Newton with LU stops.
8. Powell singular converges linearly; Brown almost-linear n = 20 converges with the line search.

## Main results (`benchmark_nonlinear`)

**Comparison with the tables of math/0106029 (double precision).**

- Rosenbrock (n = 2, 10, 100, all starting points): 1 sweep for every ABS method, as in the paper. Newton needs 2-3.
- Schubert-Broyden n = 10, 50, 100: 5-6 / 8-10 / 11-14 sweeps for x0, 10x0, 100x0; the paper reports 5 / 8-10 / 11-13.
  Newton is equal or slightly better (5 / 8 / 11).
- Brown almost-linear n = 4: ABS Huang in 5 sweeps (paper: 5), implicit LU in 6 (paper: 6); from 10x0 the implicit LU
  fails, **as in the paper**. Newton needs 15-25 steps and from 1.1x0 stalls without a line search.
- Brown almost-linear n = 20: all the ABS methods reach 3.6e-15 (rounding level, so the "(o)" criterion of the paper fires
  in the same way). **Newton diverges** from x0 (first step at ~1e7) and is saved by the line search only from 1.1x0. It is
  the case for which Brown invented his method: the product equation is treated last, at a point that already satisfies
  the linear equations.
- Powell singular: all converge linearly in 30-37 sweeps (paper: Huang 44-55). One difference: in the paper the implicit
  LU diverges without a line search, here it converges in 31-37 sweeps. Probable cause: the choice of the pivot in case of
  ties or details of the dependence threshold of the original code, which we cannot check without the sources.

**Jacobian row by row (finite differences, down to ||F|| <= 1e-10).**

| problem | FD Newton | Brown, reduced FD | Brent, reduced FD |
|---|---|---|---|
| Schubert-Broyden n = 200 | 4 it, 161,800 evaluations of f_i | 4 it, 82,200 | 4 it, 82,200 |
| Brown almost-linear n = 20 | stalls | 8 it, 2,020 | 4 it, 1,020 |
| Extended Rosenbrock n = 100 | 12 it, 125,500 | 2 it, 10,600 | 2 it, 10,600 |

With the same number of iterations the reduced ABS methods halve the cost of the derivatives; when they converge in fewer
iterations (Rosenbrock, Brown) the saving reaches 10 times.

**Cost per iteration (Schubert-Broyden, analytic gradients).** The implicit LU costs 0.335 n^3 multiplications per sweep,
exactly like Newton's Gaussian elimination; the Huang methods cost 4.5-7.5 times more (1.5 / 2.0 / 2.5 n^3), as predicted
by the paper. At n = 400 the implicit LU is 40% slower than Newton in time (11.3 against 8.1 ms per iteration) because of
the indirect accesses of the compact storage.

## Honest assessment

- Where nonlinear ABS wins: problems in which some equations are linear or "almost linear" and satisfying them makes the
  others easier (Rosenbrock, Brown); expensive derivatives obtained by finite differences (factor 2 guaranteed); singular
  Jacobians with a consistent system.
- Where it does not: on "generic" well-posed problems (Schubert-Broyden) Newton converges in the same number of iterations
  or one fewer, and with the same arithmetic. The Huang methods cost much more per iteration; they are useful only if the
  stability of orthogonal projections is wanted.
- The ABS methods depend on the order of the equations (Newton does not). An automatic reordering criterion is in
  `NONLINEAR_ROBUST.md`.

## Not yet done (possible next steps)

- Multistep and quasi-Newton methods are now in `NONLINEAR_MULTISTEP.md`, based on the 2007 survey.
- The difference versions N4-N6, damping and reordering are in `NONLINEAR_ROBUST.md`. Nonlinear least squares are in
  `NONLINEAR_LEAST_SQUARES.md`.
- Trust-region globalisation and comparison with KINSOL.

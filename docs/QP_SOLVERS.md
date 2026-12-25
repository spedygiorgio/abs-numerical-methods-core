# solve_qp against other active-set solvers

Is quadratic programming with constraints that enter and leave a field where the ABS code is the one to choose? Measured on
2026-12-25 against three solvers of common use. **Answer: no.** From scratch `solve_qp` is as fast as the best of them on
random programs with at least 50 unknowns. On sequences of similar programs, as in control, DAQP is 4 to 16 times faster than
`solve_qp`, and still 2.0 to 3.4 times faster than `QpSequence`, our class that starts from the previous active set.

| Solver | Method |
|---|---|
| `absla::solve_qp` | Xia's ABS algorithm with the strategy of Goldfarb and Idnani: mathematically the same method as quadprog |
| quadprog 0.1.14 | Goldfarb-Idnani |
| DAQP 0.12.1 | dual active set, LDL^T factors updated at each change, can start from the previous active set |
| qpOASES 3.2 | online active set, made for sequences; default options and its faster "MPC" options |

To repeat: `scripts/get_qp_solvers.sh DIR` downloads and compiles the three solvers, then
`cmake -S cpp -B build -DABSLA_NATIVE=ON -DQP_SOLVERS_DIR=DIR` and `build/benchmark_qp_solvers`. Program:
`cpp/examples/benchmark_qp_solvers.cpp`. Full output, also without `-march=native`: `docs/results/benchmark_qp_solvers.txt`.

## 1. From scratch

Random programs with known solution, 4n inequalities, n/2 active, microseconds, one core at 2.1 GHz:

| n | absla | quadprog | DAQP | qpOASES MPC |
|---|---|---|---|---|
| 10 | 5.6 | 3.8 | 3.8 | 19.8 |
| 50 | 201 | 262 | 196 | 1217 |
| 200 | 10990 | 18000 | 11582 | 88816 |

Below n = 20 the others are up to 1.9 times faster; from n = 50 absla and DAQP are equal within the noise. All the errors are
below 2e-12. qpOASES is slow here because it follows a path from a program without constraints, one change at a time: it is
not meant for this use.

`XIA_FEASIBLE_DIRECTIONS.md` reports `solve_qp` 1.4 times slower than quadprog. That was measured on other programs and before
the faster kernels of `level2.hpp`; here it is not slower from n = 50.

## 2. In sequence: predictive control

A chain of masses with bounded forces and positions, 100 programs with the same G and A. Median microseconds per program:

| n | rows | `solve_qp` | `QpSequence` | quadprog | DAQP | qpOASES MPC |
|---|---|---|---|---|---|---|
| 10 | 20 | 4.1 | 2.4 | 1.9 | 1.0 | 3.8 |
| 20 | 30 | 20.0 | 8.1 | 16.1 | 4.0 | 15.7 |
| 40 | 80 | 73.7 | 24.2 | 78.6 | 11.4 | 63.6 |
| 90 | 180 | 531 | 158 | 676 | 66.8 | 438 |
| 180 | 180 | 1496 | 287 | 1203 | 112 | 1151 |

- `solve_qp` factorises G again and starts with no constraint each time. quadprog receives the factor of G; DAQP and qpOASES
  also keep the active set.
- `QpSequence` keeps Xia's Abaffian of the active rows, which does not depend on g and b. It is 1.6 to 5.2 times faster than
  `solve_qp`, more on larger programs, and 1.5 to 4 times faster than qpOASES, with differences below 1e-12. (The ranges
  include the measurements without `-march=native`.)
- DAQP remains 2.0 to 3.4 times faster than `QpSequence`. Part of the reason is probably that it treats the bounds on x and the
  two sides of a constraint directly, where absla has two dense rows for each; we did not measure this separately.

### Using it

```cpp
QpSequence q(G, constraints);          // C++: the matrices; constraints.b is the first right-hand side
QpResult r = q.solve(g, b);            // each program starts from the active constraints of the one before
```

In C `absp_dqp_create`, `absp_dqp_next`, `absp_dqp_free`; in Rust `QpSequence`. The answers are those of `solve_qp`: on 3000
random programs, with equations, redundant equations and 120 cases without solution, the outcome is always the same and the
solutions differ by 6e-15 at most, with 7 times fewer steps. "No solution" found from a warm start is confirmed from scratch.

## 3. Difficult programs

n = 20, 200 programs of each of nine kinds: G with condition number up to 1e12, redundant equations, repeated or nearly parallel
inequalities, 40 active inequalities at a point, incompatible constraints. absla, DAQP and qpOASES answer all 1800 correctly.
quadprog fails on two kinds: it declares "no solution" for almost all the programs with redundant equations and for many of
those with more active constraints than unknowns. The Python package `quadprog`, called directly, does the same.

So reliability with redundant constraints is an advantage over quadprog, not over DAQP and qpOASES.

## 4. What follows

- Do not present the package as a QP solver for control or as a rival of DAQP. DAQP is also plain C with fixed memory after the
  setup, while our code allocates at every step: on a small processor the gap would probably grow (not measured).
- For users who already have the package, `QpSequence` makes sequences of similar programs 1.6 to 5.2 times faster.
- What was not compared: large sparse programs, G only semidefinite (`solve_qp` refuses it, DAQP and qpOASES accept it), the
  Maros-Meszaros collection, embedded hardware, qpOASES with an optimised BLAS.

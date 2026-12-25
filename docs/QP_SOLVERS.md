# solve_qp against other active-set solvers

Is quadratic programming with constraints that enter and leave a field where the ABS code is the one to choose? Measured on
2026-12-25 against three solvers of common use. **Answer: no.** From scratch `solve_qp` is as fast as the best of them on
random programs with at least 50 unknowns. On sequences of similar programs, as in control, DAQP is 5 to 17 times faster than
`solve_qp`, and still 1.4 to 3.3 times faster than a prototype of ours that starts from the previous active set.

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
| 10 | 6.5 | 4.2 | 4.2 | 21.5 |
| 50 | 290 | 322 | 293 | 1690 |
| 200 | 11134 | 17744 | 12591 | 85350 |

Below n = 20 the others are up to 1.9 times faster; from n = 50 absla and DAQP are equal within the noise. All the errors are
below 2e-12. qpOASES is slow here because it follows a path from a program without constraints, one change at a time: it is
not meant for this use.

`XIA_FEASIBLE_DIRECTIONS.md` reports `solve_qp` 1.4 times slower than quadprog. That was measured on other programs and before
the faster kernels of `level2.hpp`; here it is not slower from n = 50.

## 2. In sequence: predictive control

A chain of masses with bounded forces and positions, 100 programs with the same G and A. Median microseconds per program:

| n | rows | absla | absla, warm prototype | quadprog | DAQP | qpOASES MPC |
|---|---|---|---|---|---|---|
| 10 | 20 | 7.3 | 2.3 | 3.5 | 1.6 | 6.4 |
| 20 | 30 | 34.8 | 9.5 | 30.4 | 6.0 | 24.5 |
| 40 | 80 | 128 | 34.4 | 134 | 18.6 | 113 |
| 90 | 180 | 946 | 231 | 1295 | 113 | 817 |
| 180 | 180 | 2616 | 431 | 1735 | 157 | 1996 |

- `solve_qp` factorises G again and starts with no constraint each time. quadprog receives the factor of G; DAQP and qpOASES
  also keep the active set.
- The **warm prototype** (class `WarmAbsSolver` in the benchmark, not in the library) keeps Xia's Abaffian of the active rows,
  which does not depend on g and b. It is 3 to 6 times faster than `solve_qp`, and 1.7 to 4.6 times faster than qpOASES,
  with differences below 1e-12.
- DAQP remains 1.4 to 3.3 times faster than the prototype. Part of the reason is probably that it treats the bounds on x and the two sides
  of a constraint directly, where absla has two dense rows for each; we did not measure this separately.

## 3. Difficult programs

n = 20, 200 programs of each of nine kinds: G with condition number up to 1e12, redundant equations, repeated or nearly parallel
inequalities, 40 active inequalities at a point, incompatible constraints. absla, DAQP and qpOASES answer all 1800 correctly.
quadprog fails on two kinds: it declares "no solution" for almost all the programs with redundant equations and for many of
those with more active constraints than unknowns. The Python package `quadprog`, called directly, does the same.

So reliability with redundant constraints is an advantage over quadprog, not over DAQP and qpOASES.

## 4. What follows

- Do not present the package as a QP solver for control or as a rival of DAQP. DAQP is also plain C with fixed memory after the
  setup, while our code allocates at every step: on a small processor the gap would probably grow (not measured).
- For users who already have the package, a warm start in `solve_qp` would be worth adding: 3 to 6 times on sequences.
- What was not compared: large sparse programs, G only semidefinite (`solve_qp` refuses it, DAQP and qpOASES accept it), the
  Maros-Meszaros collection, embedded hardware, qpOASES with an optimised BLAS.

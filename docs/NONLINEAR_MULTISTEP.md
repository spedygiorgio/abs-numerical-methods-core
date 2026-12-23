# Multistep and quasi-Newton nonlinear ABS

Code: `cpp/include/absla/nonlinear_multistep.hpp`, test `cpp/tests/test_nonlinear_multistep.cpp` (25 checks), benchmark
`cpp/examples/benchmark_nonlinear_multistep.cpp` (output in `docs/results/benchmark_nonlinear_multistep.txt`). The basic
version is in `NONLINEAR_ABS.md`.

Source: A. Galántai, E. Spedicato, *ABS methods for nonlinear systems of algebraic equations*, Università di Bergamo,
2007, <https://hdl.handle.net/10446/329>, sections 5.1 and 5.3.

## What is implemented

| function | algorithm of the survey | idea | cost per iteration |
|---|---|---|---|
| `solve_multistep` | N3 (block, multistep) | one ABS sweep, then `t` sweeps with the same directions, only values of f | 1 Jacobian, order t+2 |
| `solve_quasi_newton`, `InverseN8` | N8, N10 | Jacobian only at x0, then Broyden; P = A^-1 with Sherman-Morrison | O(n^2) |
| `solve_quasi_newton`, `QRN9` | N9, N11 | as above, A^T = QR updated with Givens rotations | O(n^2) |
| `solve_quasi_newton`, `GeneralN7` | N7 (Huang) | full sweep on the fixed rows of A (serves as a check) | O(n^3) |
| `moving = false` | classical Broyden | all the f at the same point: it is the reference | O(n^2) |

Reading choices: V = I everywhere; u_k = y_k (every block is differentiated at the current point); in N3 the sum that
defines u_k is taken up to k. `restart_on_increase` (recomputing the Jacobian when ||F|| grows) is our own addition, off by
default.

## What the tests check

- t = 0 coincides with the basic nonlinear ABS; one block of size n coincides with Shamanskii's method (Newton with fixed
  Jacobian steps).
- Measured order 2.04, 3.10, 4.14 for t = 0, 1, 2: Theorem 5 of the survey (t+2).
- N7 and N9 give the same iterates; with fixed points the inverse and QR forms coincide (both are Broyden).
- Quasi-Newton: a single Jacobian for the whole solve, cost per iteration x4 when n doubles.
- Dependent equations are removed from the block.

## Results

The survey contains no numerical tables: it summarises in words the experiments of Jeney and Galántai, published in works
we do not have. The comparison is therefore with those conclusions, on our test problems.

**Multistep.** On Schubert-Broyden n = 100, t = 2 brings the iterations from 4 to 2 and the equivalent evaluations of F
from 409 to 209. At n = 400 (t = 3) the multiplications and the work on F halve, but the time is worse than Newton (29 ms
against 22) because of the memory accesses of our explicit H. The gain is there when evaluating F and the Jacobian costs
more than the algebra.

**Quasi-Newton, easy problems.** N9 and N11 are the fastest: on Schubert-Broyden n = 400, 10 ms and 5 ms against 22 for
Newton, with a single Jacobian. The number of iterations is the same as Broyden's.

**Quasi-Newton, robustness** (7 problems x 4 starting points, 28 cases, without restart):

| | t = 1 | t = 3 |
|---|---|---|
| inverse / QR Broyden | 25 / 24 | 22 / 22 |
| ABS N8 / N9 (N10 / N11) | 15 / 18 | 26 / 16 |

- The survey reports that N8/N9 are "almost as good as Broyden". In our cases they are on regular problems, but they solve
  fewer hard problems (singular Powell, Brown).
- It reports that multistep QR is a little better than multistep QR Broyden: not here (16 against 22).
- It reports that multistep with the inverse is about even: here it is a little better (26 against 22).
- With the restart N9 rises to 25 cases (QR Broyden: 27).

With damping and the Jacobian recomputed when needed (`solve_quasi_newton_robust`) the cases solved grow a lot: see
`NONLINEAR_ROBUST.md`, sec. 5.

The differences may depend on the test problems (Jeney used 100, from a collection we do not have) and on the line search,
which the survey does not specify.

## Not done

- Algorithms N4-N6 (finite-difference versions of Schmidt-Hoyer and Jeney) are now in `NONLINEAR_ROBUST.md`.
- The test collection of Roose and others, used by Jeney.
- Versions with contiguous memory to make the time of the multistep competitive.

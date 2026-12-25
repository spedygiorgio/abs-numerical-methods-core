# Xia's symmetric algorithm and feasible direction methods

Source: Spedicato and Xia, *ABS methods for nonlinear optimization*, in E. Spedicato (ed.), *Algorithms for Continuous
Optimization*, NATO ASI 434, Kluwer 1994, pp. 333-356, sections 4.2, 8 and 9 (`papers/LITERATURE.md`, key NATO94; PDF kept
locally only). Formula numbers are those of the chapter.

| file | content |
|---|---|
| `cpp/include/absla/xia.hpp` | `XiaAbaffian`: Xia's algorithm with addition and removal of rows and a BFGS update of G |
| `cpp/include/absla/incremental.hpp` | `IncrementalLx::remove_equation`: removal of an equation from the compact implicit LX |
| `cpp/include/absla/quadratic_programming.hpp` | `solve_qp`, `solve_equality_qp`, `find_feasible_point` |
| `cpp/include/absla/feasible_direction.hpp` | `minimize_linear_constraints`: Wolfe, Rosen and Xia as a single method |
| `cpp/tests/test_xia.cpp`, `test_qp.cpp`, `test_feasible_direction.cpp` | 76 checks (in ctest) |
| `cpp/examples/benchmark_active_set.cpp`, `scripts/qp_vs_quadprog.py` | measurements; output in `docs/results/benchmark_active_set.txt` |

## 1. Xia's algorithm

It is Huang's method (`z_i = w_i = a_i`) with `H_1 = G^-1`, G symmetric positive definite. If G is the Hessian, or an
approximation of it, the final Abaffian is

    H = G^-1 - G^-1 A^T (A G^-1 A^T)^-1 A G^-1                 (8.7), (9.5)

and `d = -H g` is the Newton step that stays on the constraints `A x = b`. The code does not store H but the complete basis
of the normalised search vectors, `J = [P | P*]`, with

    J J^T = G^-1   (9.10),    H = P* P*^T   (8.13),    A P = R^T,  R upper triangular.

These are exactly the matrices J and R of the method of Goldfarb and Idnani (1983): the two methods coincide in the
implementation too, not only in the direction.

### Adding and removing a constraint

- **Addition**: a Householder reflection on the columns of P*. Cost O(n(n-m)).
- **Removal of row k**: plane rotations on the columns of P from k on. Cost O(n(m-k)).
- The change of H has **rank one**: `H_new = H + u u^T / (y^T y)`, with `R^T y = e_k`, `u = P y`. The chapter (p. 351)
  says that the correction has rank one and that the vectors come from triangular systems, but refers to Xia, Liu and
  Zhang (1993), which we do not have, for the formulas.
- For the **compact implicit LX** removal is the inverse of the exchange made by the ABS step: the equation leaves, a pivot
  variable becomes free again. `B^-1` (B = pivot columns) is also needed, and is obtained with the same exchange. Cost
  O(nm). It is enabled with `removable = true`; without it, the class behaves and costs as before.

### What comes from the chapter and what we derived

| from the chapter | derived here (and verified in the tests) |
|---|---|
| (8.3), (8.6)-(8.20), (9.3)-(9.12), read from the page images | explicit formula of the rank-one correction |
| cost O(n^2) of addition and removal | addition with Householder, removal with rotations |
| existence of the quasi-Newton update of H in O(n^2) | BFGS formula for J; R does not change if the step stays on the constraints |
| Wolfe, Rosen, Goldfarb-Idnani as cases of the class | removal in the compact implicit LX |
| | active-set strategy and line search of `feasible_direction.hpp` |

## 2. One class for three classical methods

Every feasible direction has the form `d = -H^T Z H g`, Z symmetric positive definite (8.8).

| Abaffian | Z | method |
|---|---|---|
| implicit LX | I | Wolfe's reduced gradient (1967) |
| Huang | I | Rosen's gradient projection (1960) |
| Xia, `H_1 = G^-1` | G | Goldfarb-Idnani (1983), projected Newton or quasi-Newton |

The tests compare every direction with its classical definition.

### Three remarks on the text

1. **Xia needs Z = G, not Z = I.** The chapter presents the three methods as cases of (8.6), that is Z = I, and CEJOR10
   writes "for W = I". With `H_1 = G^-1`, however, `H^T H g` is not (8.7). With Z = G everything works, because an Abaffian
   satisfies `H H_1^-1 H = H`, so `H^T G H g = H g`.
2. **Sign of (8.6).** With `x_new = x - alpha p` (8.1) descent requires `p^T g > 0` (8.4), while (8.6) has
   `p = -H^T H g`. It is probably a misprint.
3. **The direction (8.19) does not depend on the Abaffian.** The columns of `U*` are a basis of Null(A), and the minimum of
   the quadratic model on Null(A) is the same with any basis: it is always (8.7). The chapter instead distinguishes Huang
   (Goldfarb-Idnani) from the implicit LU ("a method considered by Fletcher"): the implementation changes, not the
   direction.

   This gives a simple answer to the question left open on p. 350, whether the classes (8.6) and (8.19) generate the same
   directions. Let N be a basis of Null(A). The directions (8.19) are `-N M N^T g` with `M = (N^T G N)^-1`, and as G
   varies every symmetric positive definite M is obtained. In (8.8) `H = V N^T` with V of full rank, so
   `H^T Z H = N (V^T Z V) N^T`: again any `M = V^T Z V`, as Z varies. The two classes therefore **coincide** if Z is free.
   It is our own argument, a few lines long: it should be checked by someone who knows the literature before it is cited.

## 3. Use

```cpp
#include "absla/absla.hpp"
using namespace absla;

// minimum of 1/2 x^T G x + g^T x;  first c.equalities rows a^T x = b, the others a^T x >= b
LinearConstraints c{A, b, 2};
QpResult q = solve_qp(G, g, c);                     // q.x, q.lambda, q.active, q.status

// any smooth function; x0 need not be feasible
Objective f = [&](const Vector& x, Vector& grad) { grad = ...; return ...; };
FeasibleDirectionResult r = minimize_linear_constraints(f, c, x0);   // Xia with BFGS

// Abaffian with rows that come and go
XiaAbaffian h(G);
h.add_row(a);  h.remove_row(0);  Vector d = h.apply(grad);           // d = H g
```

`find_feasible_point(c, x0)` gives the feasible point closest to x0, or proves that none exists: it is `solve_qp` with
G = I, that is Huang with the Goldfarb-Idnani strategy (Zhang 1995).

## 4. Results

Xeon 2.1 GHz, one core, `cmake -DABSLA_NATIVE=ON`.

**Cost of a change** (milliseconds, n/2 rows present; removal of the first row, the worst case):

| n | Xia: addition | removal | from scratch | LX: addition | removal | from scratch |
|---|---|---|---|---|---|---|
| 200 | 0.031 | 0.079 | 3.9 | 0.020 | 0.010 | 0.9 |
| 800 | 0.57 | 1.45 | 308 | 0.35 | 0.22 | 62 |

At n = 800 removing a constraint costs about 200 times less than starting again (Xia) and 290 times less (LX). After 5000
random changes (n = 20) the error on H is 8e-15 and `|A Z|` for the implicit LX is 5e-15.

**Quadratic programming.** 300 small random problems agree with the exhaustive search over all the active sets. Against
`quadprog` (C code of the same method), 3n inequalities:

| n | absla | quadprog |
|---|---|---|
| 100 | 9.0 ms | 6.6 ms |
| 200 | 65 ms | 46 ms |
| 400 | 625 ms | 461 ms |

The solutions agree (full table in the results file). **No speed advantage**: it is the same algorithm, and our code is
about 1.4 times slower. With cond(G) = 1e10 `quadprog` stops at a non-optimal point (objective +2.3%) if the function is not
scaled first; ours does not. A later comparison, with DAQP and qpOASES too, is in `QP_SOLVERS.md`.

**Feasible directions** (n = 50, 100 inequalities, tolerance 1e-6), iterations:

| cond(G) | Wolfe | Rosen | Xia (BFGS) |
|---|---|---|---|
| 1e1 | 410 | 50 | 47 |
| 1e2 | 145 | 60 | 54 |
| 1e3 | 1048 | 151 | 74 |
| 1e4 | 4979 | 678 | 118 |

Wolfe and Rosen are steepest-descent methods on the active face: linear convergence, which worsens with the conditioning.
The method to use is Xia's; the other two serve to show the unification. All three solve seven Hock-Schittkowski problems
with linear constraints (HS28, 35, 36, 62, 76, 86, 112).

## 5. Limits

- Dense matrices. For large sparse problems another representation is needed (`kkt_sparse.hpp` treats only equality
  constraints).
- `solve_qp` requires G positive definite.
- `minimize_linear_constraints` finds a Kuhn-Tucker point, which for nonconvex functions may not be the global minimum.
  At degenerate vertices it uses Bland's rule after many null steps: for Rosen and Xia this is not a formal guarantee
  against cycling.
- If a redundant equation is skipped by `IncrementalLx` and then one of those it depended on is removed, the skipped
  equation does not come back by itself. The two solvers of this document take care of the inequalities by checking them
  all at every step.
- Since version 2.1 `solve_qp` is also in C (`absp_dqp`) and in Python (`qp`), and since 2.2 `minimize_linear_constraints`
  with Xia's method too (`absp_dminimize`).
- Xia's stopping criterion does not depend on the units of measure. On 108,000 random problems with f multiplied by
  1e-12, 1 or 1e12 and x by 1e-9, 1 or 1e9, 7 end without reaching the tolerance. On the 64,800 convex quadratic ones no
  result returned as good is wrong. Before, with small gradients, the starting point was almost always taken for the
  solution.

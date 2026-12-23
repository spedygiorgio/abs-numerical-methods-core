# Rank-one update

Source: K. Amini, *Solving rank one revised linear systems by the scaled ABS method*, ANZIAM J. 46 (2004) 225-236
(`papers/LITERATURE.md`, key AM04; PDF kept locally only). Formula numbers are those of the paper.

| file | content |
|---|---|
| `cpp/include/absla/rank_one.hpp` | `solve_rank_one_revised`: Amini's Algorithm 1, for every method of the scaled ABS class |
| `cpp/include/absla/incremental.hpp` | `IncrementalLx::rank_one_update`: the same idea on the compact form of the implicit LX, repeatable; `solve` and `correct` |
| `cpp/tests/test_rank_one.cpp` | 35 checks (in ctest) |
| `cpp/examples/benchmark_rank_one.cpp` | measurements; output in `docs/results/benchmark_rank_one.txt` |

## 1. The problem and the method

`A x = b` has been solved and the matrix becomes `A' = A + u v^T`: a row changes (`u = e_i`), a column changes
(`v = e_j`, the simplex step), or a quasi-Newton correction is added. The new general solution is wanted without starting
from scratch.

With `t = v^T x`, the new system is equivalent to

    A x = b - t u,        v^T x = t.                                  (3.4)

The ABS vectors already computed solve the first equation for every t: `x(t) = r2 + t r1 + H^T q`, with `A r1 = -u`,
`A r2 = b` (3.5)-(3.6). A single scalar equation remains. With `s = H v` and `sigma = 1 - v^T r1`:

| case | condition | result |
|---|---|---|
| 1(a) | `s = 0`, `sigma != 0` | t is obtained; the Abaffian does not change |
| 1(b) | `s = 0`, `sigma = 0`, `v^T r2 = 0` | the rank drops by one, r1 enters the null space |
| 1(c) | `s = 0`, `sigma = 0`, `v^T r2 != 0` | no solution |
| 2 | `s != 0` | one more ABS step, with the equation `v^T x = t` |

Cost: O(mn + n^2), against O(mn^2) to start again.

## 2. What we changed or added

1. **Choice of the pivot.** The paper uses case 2 as soon as `s` is not zero. If v is *almost* a combination of the rows of
   A, s is tiny and case 2 divides by its square, even when sigma is an excellent pivot. The solution found is formally
   right, but huge, and digits are lost (table 3). By default we compare the two pivots; `RankOnePivot::Paper` follows the
   paper literally.
2. **Dependent rows in A.** The paper in practice assumes that `A x = b - t u` has a solution for every t. If A has
   dependent rows and u leaves the range of A, t is determined and the rank can increase: the case is handled.
3. **Sign.** On p. 233 the update of `H_{m+2}` is printed with `+`; with `w^T H v = 1` it needs `-`, as in (2.9) of the same
   paper. We take it to be a misprint.
4. **Repeated updates.** Remark 3 suggests applying the algorithm twice for a rank-two correction (BFGS, DFP). As written
   this is not enough: the algorithm starts from the vectors `p_i` and `k_i` of the previous system, but does not produce
   those of the modified system. Sequences need a representation that is itself updated: this is point 3 below.

## 3. The repeatable version: `IncrementalLx::rank_one_update`

The compact implicit LX keeps the table `x_B = B^-1 y + C^T x_N` (B = pivot columns). t is introduced as an auxiliary
unknown and eliminated, in one of two ways:

- **(i)** by dividing by `sigma = 1 + v_B^T B^-1 u`: this is the Sherman-Morrison formula, the pivot columns stay;
- **(ii)** with two exchanges: a free unknown enters the pivots, another one leaves.

Way (i) is impossible if the new B is singular, even when `A'` is a good matrix with m < n; way (ii) covers exactly that
case. (i) is used when the correction of C does not exceed 1 in modulus, otherwise (ii). These formulas are derived by us,
they do not come from the paper. Cost O(nm), and afterwards further updates, additions and removals can be made.

If an equation becomes a combination of the others, it leaves the table and the result says which one (`RankReduced`); if
the new system is contradictory the state stays as before (`Incompatible`).

```cpp
IncrementalLx lx(n, 1e-10, 1e-8, true);          // true = editable
for (std::size_t i = 0; i < m; ++i) lx.add_equation(A.row(i), b[i]);
lx.rank_one_update(u, v);                         // A <- A + u v^T
lx.solve(b2);                                     // another right-hand side, O(m^2)
```

## 4. Measurements

One processor, random matrices. The full table is in `docs/results/benchmark_rank_one.txt`.

**Times** (milliseconds, implicit LX):

| m | n | update | from scratch | ratio |
|---|---|---|---|---|
| 100 | 200 | 0.034 | 0.74 | 22 |
| 200 | 400 | 0.171 | 6.90 | 40 |
| 400 | 800 | 0.786 | 62.3 | 79 |
| 800 | 800 | 1.885 | 131 | 70 |

"From scratch" is our `solve_implicit`, not blocked: against LAPACK the ratio would be smaller.

**Near dependence** (`v = A^T w + eps * noise`, m = 20, n = 40): norm of x and residual

| eps | paper | compared pivots | implicit LX |
|---|---|---|---|
| 1e-1 | 9.9, 1e-14 | 1.8, 3e-15 | 2.6, 4e-15 |
| 1e-3 | 9.9e2, 9e-13 | 1.7, 2e-15 | 2.4, 3e-15 |
| 1e-5 | 9.9e4, 7e-11 | 1.7, 3e-15 | 2.4, 3e-15 |
| 1e-7 | 9.9e6, 8e-9 | 1.7, 2e-15 | 2.4, 5e-15 |

**Long sequences** (one row replaced k times, m = 50, n = 100). The table stays accurate: after 3000 replacements the error
on `A B^-1 = I` is 3e-14. The x carried forward, however, **grows without limit** (2e2 after 100 replacements, 2e17 after
1000): an unknown that becomes free again keeps its value, and the component in the null space is amplified. It also
happens with removals and additions alone (`remove_equation`, PR 16), so it does not depend on the rank-one update. The
remedy is `solve(b)`, which recomputes x from the table in O(m^2): norm 3.4 and relative residual 1e-15 after 3000
replacements.

## 5. Limits

- It is algebra equivalent to Sherman-Morrison and to the basis exchange: the advantage is in the generality (m < n,
  general solution, change of rank), not in a new formula for the square case.
- If an intermediate matrix of the sequence is nearly singular, the error that arises stays in the table: it is better to
  rebuild it. The class does not notice by itself.
- Redundant equations are not stored: after an update they must be presented again.
- Not done: sparse version, use in the simplex method.

Since version 2.1 `IncrementalLx::rank_one_update` is also in C (`absp_dstream_rank_one`) and in Python
(`Stream(n, "editable").rank_one`). There the solution is recomputed from the table after every change, so x does not grow
in long sequences.

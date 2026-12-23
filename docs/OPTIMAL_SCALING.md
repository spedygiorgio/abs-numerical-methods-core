# Optimal scaling (Spedicato and Yang, 1990)

Source: **SY90**, E. Spedicato, Z. Yang, *Optimally conditioned scaled ABS algorithms for linear systems*,
J. Optim. Theory Appl. 67 (1990) 141-150.

Formulas checked against the pages of the paper on 23 December 2026.

| file | content |
|---|---|
| `cpp/include/absla/optimal_scaling.hpp` | `solve_optimally_conditioned` and the measures (`update_matrix`, `condition_number`, `projector_norm`, `bordered_condition_bound`) |
| `cpp/tests/test_optimal_scaling.cpp` | checks (in ctest) |
| `cpp/examples/benchmark_optimal_scaling.cpp` | experiments; output in `docs/results/benchmark_optimal_scaling.txt` |

## In short

- The choice of the paper works as promised: the update matrix becomes the identity.
- It does not define new methods. Every ABS method with `H_1 = I` can be written in this form, with the same iterates.
- For the methods in use (Huang with reprojection, implicit LX, implicit QR) the accuracy does not improve.
- It improves a lot with arbitrary parameters, which however remain less accurate than Huang.

## 1. What the paper says

The Abaffian depends on the parameters through the update matrix `B_i = W_i^T A^T V_i`:
`H_{i+1} = I - A^T V_i B_i^{-1} W_i^T`. At each step `C_i = B_i^T B_i` gains a row and a column. For a bordered matrix,
with `f^2 = d^T C^{-1} d / mu < 1`, the bound

```
cond [C d; d^T mu]  <=  max(lmax(C), mu) / min(lmin(C), mu) * (1 + f) / (1 - f)
```

holds. The last factor is minimal when `d = 0`. With `m = n` and A nonsingular this is obtained by choosing

```
v_i = A^{-T} H_i s        (s arbitrary),        w_i = H_i^T t,   w_i^T H_i s = 1
```

Used at every step, the choice gives `B_i = I` (Theorem 3.6). The class contains Broyden's optimally stable algorithms
(Theorem 3.5). With `s = a_i`, `z_i = H_i a_i` and `w_i = z_i / z_i^T z_i` modified Huang is obtained. The paper reports no
numerical experiments.

**Implicit assumption.** Step 1 allows any `H_1`, but (9), (10) and the property `H_i^2 = H_i`, on which the proofs rest,
require `H_1 = I`. Our code enforces it.

**A clarification.** After (54) the paper says that any `w_i` with `w_i^T H_i s = 1` will do. This is true for `H_{i+1}`,
which does not change if `w_i` is replaced by `H_i^T w_i`. But `B_i = I` holds only with the projected vector, (50):
otherwise `B_i` is triangular. Our code always projects.

**Misprints** (they do not affect the results):

| where | printed | correct |
|---|---|---|
| (12) | `z_i = A u_i` | `z_i = A^T u_i` (with `u_i = e_i` it must give `a_i`, that is, Huang) |
| (48) | `H_i v_j` | `H_i A^T v_j` |
| after (36) | `u^T u + mu_1 = mu` | `u^T u + mu_1^2 = mu` |
| before (55) | condition (5) on `z_i` | condition (7) |

## 2. What we derived ourselves

These points are **not** in the paper.

1. **The inverse is not needed.** Starting from any scaling vector `v`, that is with `s = A^T v`,
   `A^{-T} H_i A^T v = v - sum_{j<i} (w_j^T A^T v) v_j`: a Gram-Schmidt step on `v`. It also holds for rectangular
   systems and with redundant equations. It costs one more vector of length `m` per step.
2. **It is a way of writing a method, not a method.** The new `v_i` differs from the old one by a combination of the
   previous ones, so the iterates and the Abaffians do not change. In terms of matrices, if `B = L U`, `V` is replaced by
   `V U^{-1}` and `W` by `W L^{-T}`. In exact arithmetic x is the same; only the rounding errors can change. Verified on
   eight methods.
3. **It is close to reprojection**, for every method and not only for Huang (a case already noted in the paper). The new
   `A^T v_i` is `H_i A^T v_i`, so the step computes `H_i (H_i A^T v_i)`, the double product of modified Huang.
4. **`cond(B) = 1` does not guarantee stability.** `H_i` is an oblique projector, and the condition number of `B` does not
   see the angle between `w_i` and `s_i = H_i A^T v_i`. The norm of `H_i` is 1 only with the minimum-norm choice of the
   paper, `w_i = s_i / (s_i^T s_i)`.
5. **Where the gain comes from.** Rounding leaves small violations in the equations already treated. The ordinary step
   unloads all of them on equation `i`, along a wrong direction; the new `v_i` subtracts them. If everything else is kept
   and the old step is put back, the gain disappears (column "old step").

## 3. Results

Relative error on x, n = 100, median of 11 systems with an assigned condition number.

**cond(A) = 1e10** (LU with partial pivoting: 7.4e-08)

| method | ordinary cond(B) | ordinary | reprojection | old step | optimal scaling |
|---|---|---|---|---|---|
| Huang | 1.9e+18 | 6.9e-01 | 1.1e-07 | 1.2e-07 | 2.9e-07 |
| implicit LX | 1.0e+10 | 1.7e-07 | 1.7e-07 | 2.0e-07 | 4.1e-07 |
| implicit LU without pivoting | 1.0e+10 | 5.6e-06 | 5.6e-06 | 6.4e-04 | 9.8e-06 |
| implicit QR | 2.2e+18 | 1.4e-07 | 1.4e-07 | 1.1e-07 | 1.3e-07 |
| random z = w | 1.7e+12 | 2.0e-04 | 1.3e-03 | 1.9e-04 | 5.7e-06 |
| oblique Huang, cos = 0.9 | 1.3e+10 | 2.4e+15 | 7.3e+12 | 6.5e+12 | 3.9e+05 |

- **Ordinary Huang** gains six digits, but reprojection already gives the same ones, and is 2-3 times more accurate.
- **Implicit LX and implicit QR** are already accurate. The implicit QR has `cond(B)` equal to 1e18 and is the most
  accurate in the ordinary form: `cond(B)` does not predict the error.
- **Random parameters**: 35 times better than the ordinary form, 230 times better than reprojection. They remain 50 times
  worse than Huang with reprojection.
- **Oblique updates**: seven orders of magnitude less than with reprojection, but the result remains unusable.
- For the implicit QR optimal scaling loses biorthogonality on very ill-conditioned systems (`cond(B) - 1` reaches 1e4 with
  cond(A) = 1e10). The error on x is not affected.

**Conditioning and stability**, cond(A) = 1e6. `cos` is the cosine of the angle between `w_i` and `s_i` (1 = Huang). The
norms are the largest in five steps, from n/2 to n-1; `x_i` is relative to the solution.

| cos | cond(B) - 1 | norm of H_i | norm of x_i | error | error with minimum-norm w |
|---|---|---|---|---|---|
| 1 | 3.8e-11 | 1.0 | 1.0 | 3.4e-11 | 3.4e-11 |
| 0.99 | 3.5e-11 | 1.0 | 1.3e+15 | 1.4 | 3.4e-11 |
| 0.9 | 3.6e-11 | 1.2 | 8.6e+17 | 7.7e+02 | 3.4e-11 |
| 0.5 | 5.2e-11 | 3.5 | 4.2e+22 | 3.9e+07 | 3.4e-11 |

`cond(B)` is 1 in all the rows, and the norm of `H_i` also stays small. What grows are the intermediate iterates: the digits
are lost when x comes back from 1e17 to 1.

**Time**, n = 400: 0.149 s, against 0.140 s with reprojection in the same representation and 0.029 s with block modified
Huang.

## 4. Conclusions

- To solve a system, modified Huang (accuracy) and implicit LX (speed) remain the right choices.
- `solve_optimally_conditioned` is worth it for those who try new parameters: for the same method it limits the damage of
  rounding, and it returns biorthogonal vectors `s_i`, `w_i` ready for use.
- `UpdateChoice::MinimalNorm` makes `H_i` an orthogonal projector but does not touch `z_i`. With `z_i = e_i` the direction
  may turn out almost orthogonal to `s_i` and the error explodes; it is safe with `z_i = s_i` or `z_i = a_i`.

# Adaptive reprojection: "twice is enough"

In exact arithmetic the Abaffian satisfies `H H = H` (with `H_1 = I`), so projecting a search direction a second time, `p <- H^T p`, changes
nothing. With rounding errors it removes what the first product left along the directions already treated. The library could do this never or
at every step (`reprojections`). It can now also do it only where it is needed (`reproject_kappa`).

| Reference | Content |
|---|---|
| J. Abaffy, *Reprojection of the conjugate directions in ABS classes, Part I*, Acta Polytechnica Hungarica 13(3), 2016, 7-24 | the rule and its error bound |
| J. Abaffy, *the same, Part II*, Univ. of Bergamo, working paper 1/2017 | 22 methods on random and Pascal matrices, in MATLAB |
| J. Abaffy, V. Moriggia, *Twice is enough method for A^T A conjugate directions and for biconjugate directions*, Miskolc Math. Notes 25, 2024, 5-19 (CC BY) | the rule for `v_i = A p_i`; the constant 1.25 |

The rule implemented is the one printed in the paper of 2024. It is due to Kahan and Parlett for orthogonal vectors.

## The rule

With `x' = H^T z`, `x'' = H^T x'` and `mu` a squared length:

1. if `mu(x') > mu(z) / kappa`, take `x'`;
2. otherwise compute `x''`; if `mu(x'') >= mu(x') / kappa`, take `x''`;
3. otherwise `z` depends on the previous directions: take 0.

`mu(x)` is `x^T A x` when `v_i = p_i` and `||A x||^2` when `v_i = A p_i`. In our implementation the products `H A^T v` and the directions of the
other subclasses use `x^T x`.

| Where | How |
|---|---|
| `solve_generic`, `solve_limited_memory` | `Options::reproject_kappa`; the result counts the repetitions in `reprojected` |
| `abs_cg`, `abs_gmres`, `abs_lsqr`, `abs_craig` | `IterativeOptions::reproject_kappa` |
| C, Rust, Python, R | always on in ABS-Craig (`ABSP_ABS_CRAIG`, `"abs-craig"`), with `kappa = 2`; nothing to set |

**Our addition: `mu(z)` for free.** As published, the rule needs a product with A to know `mu(z)`, which for a full matrix costs as much as the
projection it may save. When `w_i = z_i` the parts removed from `z` are orthogonal in the scalar product of the subclass, so by Pythagoras
`mu(z) = mu(p) + sum_j c_j^2 / (z_j^T s_j)`, where the `c_j = s_j^T z` are already computed. The iterative methods use this. `solve_generic`, the
reference version, uses the products.

**Our addition: ABS-Craig starts again.** In case 3 no direction is left, but the residual may still be above the tolerance. `abs_craig` then computes
the true residual, forgets the stored vectors and continues from the point reached, as long as each new start at least halves the residual.

## Results

`examples/benchmark_reprojection.cpp`; output in `docs/results/benchmark_reprojection.txt`.

**Conjugate directions** (ten choices of `z_i` and `w_i`, among the 22 of the paper). The number is the largest cosine between two directions in the
scalar product of A: 0 is perfect, 1 is useless.

| Matrix | Method | once | adaptive, 1.25 | always |
|---|---|---|---|---|
| Pascal, n = 10 | `z = a_i, w = A p` | 7e-1 | 5e-11 | 4e-11 |
| Pascal, n = 10 | `z = a_i, w = z` | 4e-5 | 5e-11 | 2e-11 |
| cond 1e8, n = 200 | `z = a_i, w = A p` | 7e-4 | 5e-10 | 5e-10 |
| cond 1e8, n = 200 | `z = e_i, w = z` | 4e-10 | 4e-10 | 4e-10 |
| cond 1e8, n = 200 | `z = r_i, w = a_i` | 2e-4 | **3e-2** | 6e-9 |

* The conclusion of the paper holds: where one projection loses the conjugacy, the second one recovers it, and the rule finds the steps
  that need it.
* `z = e_i, w = z` (implicit Cholesky) never needs a second projection.
* With `kappa = 1.25` the savings are small on ill-conditioned matrices: nearly every step is repeated. `kappa = 100`, the value of the first
  paper, saves more, and is less safe: with `z = e_i, w = a_i` and cond 1e8 it loses the conjugacy completely.
* **The rule can fail when `w_i` is a row of A** (last line of the table). There the projection is oblique, and a vector can keep its length while
  its error grows. Use `reprojections = 1` in these cases.
* Case 3 is strict: on the Pascal matrix with n = 20 it discards up to 8 of the 20 directions. The equations left out are still satisfied
  to 4e-12 or better, but the rank reported is too small.

**ABS-CG, ABS-GMRES, ABS-LSQR.** No gain: iterations, residual and error are the same in all our tests with one projection, two, or
the adaptive rule. `apply_transpose` removes the previous directions one after the other (modified Gram-Schmidt), and this is
enough. With `kappa = 1.25` most steps are usually repeated, and the time grows by up to 70%. So the rule stays off.

**ABS-Craig.** Here it matters. 360 compatible systems, three shapes, condition from 1e2 to 1e10, tolerances 1e-8 and 1e-12; "solved" means that the
true residual is within the tolerance.

| Method | solved | tol 1e-8 | tol 1e-12 |
|---|---|---|---|
| ABS-Craig, one projection (before) | 221 of 360 | 160 of 180 | 61 of 180 |
| ABS-Craig, adaptive with `kappa = 2` | 350 of 360 | 180 of 180 | 170 of 180 |
| Craig, residuals re-orthogonalised (`ABSP_CRAIG` with `restart = -1`) | 252 of 360 | 179 of 180 | 73 of 180 |
| Craig, directions re-orthogonalised as well (C++ only) | 360 of 360 | 180 of 180 | 180 of 180 |

* Before, on ill-conditioned systems the method stopped improving and ran up to the largest number of iterations.
* On well-conditioned systems (cond up to 1e4, tolerance 1e-8) the rule costs 10 to 13% more products.
* In C, Python and R ABS-Craig is now the most reliable method for the minimum norm among the iterative ones when the system is ill-conditioned and
  the tolerance small. With tolerance 1e-8 `ABSP_CRAIG` with `restart = -1` is as good, with 40 to 50% fewer products.
* **It is not an advantage of the ABS form.** In C++ Craig's textbook method, with both residuals and directions re-orthogonalised
  (`reorthogonalize_directions`), solves all the systems with 40 to 65% fewer products.

## Not done

Methods S2Lanczos, S2psz, S2GCD and S2GCR of the paper; its Part III (subclasses S6 and S7), which we have not found; the biconjugate directions of the 2024 paper.

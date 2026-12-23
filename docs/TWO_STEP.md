# ABS with two equations per step

Sources (`papers/LITERATURE.md`; the PDFs are kept locally only):

- **AMP04**: Amini, Mahdavi-Amiri, Peyghami, *ABS-type methods for solving full row rank linear systems using a new rank
  two update*, Bull. Austral. Math. Soc. 70 (2004) 17-34.
- **ASA17**: Asadbeigi, Paripour, Babolian, Javadi, *General solution of full row rank linear systems of equations using a
  new compression ABS model*, Math. Sci. 11 (2017) 333-343 (open access).

| file | content |
|---|---|
| `cpp/include/absla/two_step.hpp` | `solve_two_step` (the two variants, in compressed form) and `params::two_step` for the general engine |
| `cpp/tests/test_two_step.cpp` | checks of the properties and of the limit cases (in ctest) |
| `cpp/examples/benchmark_two_step.cpp` | comparisons; output in `docs/results/benchmark_two_step.txt` |

## 1. The method

Let `r1`, `r2` be the residuals of the two equations at the current point. The papers scale them, `a1 <- r2 a1` and
`a2 <- r1 a2`, so that the two residuals become equal and the difference `c = r1 a2 - r2 a1` has zero residual. With `c`
removed from the Abaffian (`H c = 0`), every direction `H^T z` changes the two residuals by the same amount: a single step
annihilates both. After `i` steps the first `2i` equations hold, and the solution arrives in `ceil(m/2)` steps.

- **ASA17** uses two rank-one updates per step.
- **AMP04** groups them into a rank-two update, shifted by half a step.

In both the Abaffian loses two rows per step.

## 2. What we derived ourselves

These points are **not** in the papers.

1. **It is a scaled ABS method with one-equation steps.** The scaling vectors are `v_{2i-1} = r1 e_{2i} - r2 e_{2i-1}` and
   `v_{2i} = r1 e_{2i}` (for AMP04, `r2 e_{2i-1}`). In the odd steps the scaled residual is zero, so H changes but x does
   not. The rank reductions remain `m`: "half the steps" is a different way of counting, not less work. Verified iterate by
   iterate against `solve_generic`.
2. **AMP04 with sequential pivoting coincides with ASA17**: same pivots, same iterates.
3. **With Huang's parameters** (`z = w = A^T v`) one gets the iterates of block Huang with `block = 2`, whatever the
   scaling. Block Huang does not need it, because it uses two step lengths.
4. **Scaling with the residuals is unstable.** In ASA17, if `|r2| << |r1|`, `c` and the scaled `a2` are almost parallel and
   a factor of about `|r1/r2|` of accuracy is lost (in AMP04 the reverse). A residual that is zero in theory and 1e-17 in
   practice spoils the step.
5. **Remedy: a Givens rotation.** With `rho = hypot(r1, r2)`: `c = (r1 a2 - r2 a1)/rho` (residual 0) and
   `d = (r1 a1 + r2 a2)/rho` (residual `rho`). The scaling vectors are orthonormal, the cost is the same and the case "one
   residual zero" is no longer special. It is the default; `PairScaling::Residuals` reproduces the papers.
6. **The maximum-minor pivoting of AMP04 is less accurate than sequential pivoting.** x moves along a row of H that the
   search, done one step later, often does not eliminate. The iterates grow with n and digits are lost (table below).

## 3. Corrections to the printed algorithms

The formulas are all readable in the page images. Four, however, must be corrected:

| where | printed | correct |
|---|---|---|
| AMP04 (3.8)-(3.9) and step 7 | `M` = absolute value of the minor | minor **with its sign**, otherwise `w^T e = -1` |
| AMP04 Alg. 2, step 4 | `beta = r_{2i+1}(x_i)` | `beta = r_{2i+2}(x_i)`, as in Alg. 1 |
| ASA17 Remarks 2.9 and 3.2 | `w = 1/(sign(t) t)` | `w = 1/t`, otherwise `w^T t = -1` if `t < 0` |
| ASA17 steps 2(d) and 6(d) | if both residuals are zero, skip to the next pair | H must be updated anyway |

The last one is a substantial error: it is right that x stays put, but without updating H the following steps violate the
two equations. `x0 = 0` with `b1 = b2 = 0` is enough: in a 10 x 10 test the printed algorithm leaves a residual of 0.38,
the corrected one 3e-16.

Moreover the stability analysis of ASA17 (section 4) assumes `V = I`. The actual scaling vectors are those of point 1, which
are not orthogonal: the conclusion of "minimal perturbation of the residual" does not hold for the algorithm as written.
The orthogonality assumption does hold with the rotation.

## 4. Results (one core)

**Cost**, multiplications / n^3 with n = 400:

| m | ASA17 | AMP04 sequential | AMP04 maximum minor | ASA17 formula | AMP04 formula |
|---|---|---|---|---|---|
| 200 | 0.171 | 0.172 | 0.315 | 0.167 | 1.083 |
| 400 | 0.341 | 0.343 | 0.508 | 0.333 | 1.417 |

The formula of ASA17, `n m^2 - 2/3 m^3`, is confirmed: it is the cost of the ordinary implicit LX. The 17/12 n^3 of AMP04
depend on the dense storage of H, not on the method: with `H_1 = I` in compressed form, and without recomputing a product
already known, AMP04 (sequential pivoting) also costs `n^3/3`.

**Random systems**, n = 1000 (median of 5):

| method | error | seconds |
|---|---|---|
| ASA17, scaling of the paper | 2.3e-12 | 0.150 |
| ASA17, rotation | 5.1e-13 | 0.152 |
| AMP04, scaling and pivoting of the paper | 6.7e-08 | 0.286 |
| AMP04, rotation and sequential pivoting | 3.4e-13 | 0.146 |
| implicit LX (one equation) | 3.2e-13 | 0.176 |
| modified Huang, block 2 | 1.5e-13 | 2.463 |
| modified Huang, block 64 | 1.4e-13 | 0.445 |
| LAPACK dgesv | 9.1e-13 | 0.041 |

**One small residual** (`delta`, the other of order 1; well-conditioned A, n = 100): equation 2 for ASA17, equation 1 for
AMP04.

| delta | 1e-2 | 1e-4 | 1e-8 | 1e-12 | 1e-16 | 0 |
|---|---|---|---|---|---|---|
| ASA17, paper | 2.5e-15 | 1.5e-13 | 1.9e-09 | 2.3e-05 | 1.2e-01 | 6.7e-16 |
| AMP04, paper | 2.9e-15 | 2.7e-13 | 1.1e-09 | 2.0e-05 | 1.3e-01 | 7.6e-16 |
| both, rotation | 6e-16 | 6e-16 | 6e-16 | 6e-16 | 6e-16 | 6e-16 |

**Pivoting in the rank-two update** (rotation, median of 11 systems with solution in [-1, 1]); "max x" is the largest
component of all the iterates:

| n | sequential: max x | error | maximum minor: max x | error |
|---|---|---|---|---|
| 100 | 6 | 1.6e-14 | 16 | 4.9e-14 |
| 400 | 17 | 6.9e-14 | 2.0e+03 | 1.0e-11 |
| 800 | 26 | 5.1e-13 | 9.8e+04 | 2.0e-09 |

## 5. Conclusions

- With the rotation and sequential pivoting the method is as accurate as the implicit LX and has the same cost. The
  rank-two update is a little faster in this measurement (0.146 s against 0.176 s), probably because it goes through the
  memory half as many times, as `blocked_lx.hpp` does on a larger scale.
- **We do not confirm** the higher accuracy claimed by AMP04 with respect to Huang, modified Huang and LX: in our tests the
  algorithm as written is the least accurate. The paper reports no tables, so we cannot repeat its experiments.
- Block modified Huang is about twice as accurate on random systems and gives the minimum-norm solution, but with block 2
  it is much slower.
- Mainly of theoretical interest: for speed `solve_implicit_blocked` is preferable, for accuracy modified Huang.

**Note on block Huang.** In table 3 of the benchmark `solve_block_huang` with block 64 loses accuracy on ill-conditioned
systems (error 1.2e-5 at cond 1e10, against 1.4e-7 with block 1 or 2): inside the block the rows were not reprojected
against the previous basis. The measurement predates the correction, described in `docs/IMPLICIT_QR_BLOCK_HUANG.md`
(PR 22), which brings block 64 back to the accuracy of block 1.

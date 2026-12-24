# Quasi-Newton updates with sparsity and symmetry

Code: `cpp/include/absla/sparse_secant.hpp`. Test: `cpp/tests/test_sparse_secant.cpp`. Measurements:
`cpp/examples/benchmark_sparse_secant.cpp`, output in `docs/results/benchmark_sparse_secant.txt`.
From C: `absp_dsparse_secant`, `absp_dsparse_minimize`.

Source (PDF kept locally only): **SZ93**, Spedicato and Zhao, *Explicit general solution of the Quasi-Newton equation with sparsity
and symmetry*, Optim. Methods Softw. 2 (1993) 311-319. The paper works on the columns of B, here on the rows.

## In short

- The explicit formula of the paper works, and the update costs half of the classical least-change one (Marwil, Toint). In a
  minimiser the two need a similar number of iterations.
- This holds with **our order of the rows**. In the natural order the symmetric method can fail where a solution exists, and in
  the minimiser it is often much slower, or does not converge.
- The way of the paper to keep the matrix "quasi" positive definite makes its elements grow exponentially with n. Ours does not.
- Theorem 1 of the paper is not true when d is zero in all the free positions of a row.

## The problem and the formula

After a step d, with y the change of the function (or gradient), we look for the matrices B with

    B d = y,     some elements prescribed (usually zeros),     B symmetric.

Each row alone is a small linear system: "element = value" for the prescribed elements, plus `d^T b_i = y_i`. Huang's method solves
it in this order, and only the last step computes something. With t the starting row, prescribed values in place, and `d*` the vector d
with zeros in the prescribed positions:

    b_i = t + d* (y_i - d^T t) / (d*^T d*)                                 (15)

All the solutions are obtained by changing t in the free positions. For a general matrix this is Schubert's formula (1970):
`secant_update`. With symmetry the rows are treated one after the other, and the elements in common with the rows already treated
become prescribed: `symmetric_secant_update`. The tests check (15) and the Abaffian (14) against the Huang algorithm of this library.

## The order of the rows

For the full 2 x 2 matrix with d = (1, 0), y = (1, 1), row 1 leaves b_12 as it was, and row 2 needs b_12 = 1: the natural order
fails, the opposite order does not. **We treat the rows by increasing |d_i|.** Then, if the diagonal is free, a solution is found
whenever one exists:

- a row with d_i = 0 comes before all those with d_j != 0, so its useful elements are still free;
- a row with d_i != 0 has at least its own diagonal element.

The formula also divides by the largest numbers available. In the test, on 300 random cases, the natural order misses a solution
that exists in more than 20.

## Which update for a minimiser?

The paper leaves the question open. `minimize_sparse` is a trust-region method (Steihaug's conjugate gradients, so B can be indefinite) in
which only the approximation of the Hessian changes. Number of gradients to converge, first matrix by differences:

| problem | n | differences at each iteration | least change | explicit, our order | explicit, order of the paper |
|---|---|---|---|---|---|
| chained Rosenbrock | 100 | 988 | 819 | 726 | not in 1000 iterations |
| Broyden tridiagonal, squares | 1000 | 43 | 19 | 19 | 48 |
| Engval 1 | 1000 | 41 | 43 | 59 | 287 |
| membrane + exponential | 900 | 89 | 20 | 20 | 20 |
| Broyden tridiagonal, squares | 10000 | 43 | 19 | 19 | 66 |
| Engval 1 | 10000 | 45 | 140 | 154 | 77 |
| membrane + exponential | 10000 | 97 | 21 | 21 | 21 |

First matrix equal to the identity:

| problem | n | least change | explicit, our order | explicit, order of the paper |
|---|---|---|---|---|
| chained Rosenbrock | 100 | 813 | 730 | not in 1000 iterations |
| Broyden tridiagonal, squares | 1000 | 30 | 22 | not in 1000 iterations |
| Engval 1 | 1000 | 62 | 68 | 101 |
| membrane + exponential | 900 | 49 | 39 | 814 |
| Broyden tridiagonal, squares | 10000 | 51 | 100 | 101 |
| Engval 1 | 10000 | 161 | 62 | 83 |
| membrane + exponential | 10000 | 81 | 75 | not in 1000 iterations |

The numbers for Engval 1 jump from one size to the next, so differences by a factor of 2 on one problem mean little. On
four problems nothing can be said in general; what is clear is that the order of the paper is risky.

**Differences of gradients are a strong competitor.** With the pattern known, 3 gradients give a tridiagonal Hessian and 7 the one of
a grid (Curtis, Powell and Reid 1974), whatever n is. They need the fewest iterations, and the fewest gradients on Engval 1.
Quasi-Newton is preferable when a gradient is expensive compared with the linear algebra, and even then not always. On Rosenbrock's
chain with n = 1000 no variant converged in 1000 iterations.

**Time of one update** (n = 10000): tridiagonal 0.95 ms against 1.97 of the least change; 21 diagonals 4.3 against 7.6; grid 1.1
against 2.6.

## Positive definite matrices

Section 4 of the paper prescribes each diagonal element too, large enough to keep the leading submatrices positive definite, all but the
last. This is the option `quasi_definite`. A large diagonal element, however, enlarges the free elements of its row, and these the next
diagonal element. Our construction (`make_definite`, after Toint 1981) adds instead multiples of

    E_ij = (d_j e_i - d_i e_j)(d_j e_i - d_i e_j)^T ,

which respect the pattern, are positive semidefinite and give E_ij d = 0. Tridiagonal matrices, y = H d with H positive definite and
random, 200 cases for each n; growth = largest element divided by the largest of the data:

| n | paper: median growth | paper: largest | paper: definite | ours: median | ours: largest | ours: definite |
|---|---|---|---|---|---|---|
| 5 | 0.97 | 4e5 | 85/200 | 0.96 | 2.5 | 200/200 |
| 10 | 1e2 | 1e10 | 27/200 | 1.1 | 11 | 200/200 |
| 20 | 7e9 | 4e18 | 1/200 | 1.3 | 3.3 | 200/200 |
| 40 | 3e25 | 7e36 | 0/200 | 1.5 | 3.8 | 200/200 |

The paper does not promise a definite matrix, only an almost definite one; but a matrix with elements of 1e25 is of no use. No matrix exists
if d^T y <= 0.

## Remarks on the paper

1. **Theorem 1 does not hold when d* = 0.** The equation then contains only prescribed elements. Example: d = (0, 1), b_1 = (free, 0),
   y_1 = 1. The proof uses a component of d - d* outside the prescribed positions, but there d - d* is zero. The code reports such
   rows (`failed_rows`).
2. **With symmetry the order of the rows matters** (see above). The paper offers the orders 1..n and n..1 without saying that they can fail.
3. **Formula (17)**: the factor is printed as zero when q* = 0; it must be zero when d* = 0.
4. Section 4 says that all the eigenvalues but two are positive. If all the leading submatrices but the last are positive definite, only one
   can be non-positive, by interlacing.

## What is missing

- Constraints: `absp_dminimize` treats them, but with a dense matrix.
- A preconditioner for the conjugate gradients of the trust region.
- An update that uses several past steps together.

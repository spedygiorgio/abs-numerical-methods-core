# Smith normal form with the scaled extended integer ABS algorithm

Code: `cpp/include/absla/smith.hpp`. Tests: `cpp/tests/test_smith.cpp`. Comparison with FLINT and PARI:
`cpp/examples/benchmark_smith.cpp`, results in `docs/results/benchmark_smith.txt`.

Source: **GRMA12**, E. Golpar-Raboky, N. Mahdavi-Amiri, *Diophantine quadratic equation and Smith normal form using
scaled extended integer Abaffy-Broyden-Spedicato algorithms*, J. Optim. Theory Appl. 152 (2012) 75-96,
[doi:10.1007/s10957-011-9911-6](https://doi.org/10.1007/s10957-011-9911-6).

## What it computes

For any integer matrix A (m x n, rank r) `smith_normal_form` returns unimodular V (m x m) and U (n x n) with

    V^T A U = S = diag(s_1, ..., s_r, 0, ..., 0),   s_1 | s_2 | ... | s_r,   s_i > 0.

The s_i are unique. With c = V^T b, the system A x = b has integer solutions if and only if s_i divides c_i for
i <= r and c_i = 0 for i > r; then x = U (c_1/s_1, ..., c_r/s_r, q) for any integer q.

```cpp
#include "absla/smith.hpp"
using namespace absla;
IntegerMatrix A({{BigInt(2), BigInt(4), BigInt(4)}, {BigInt(-6), BigInt(6), BigInt(12)}, {BigInt(10), BigInt(-4), BigInt(-16)}});
SmithForm f = smith_normal_form(A);
// f.diagonal = (2, 6, 12), f.rank = 3, transpose(f.V) * A * f.U == f.S
QuadraticDiophantineResult q = solve_quadratic_diophantine(A, BigInt(4));  // x^T A y = 4
```

## The method

Two integer Abaffians are kept, one on each side of A: the rows of H_i are a basis of the integer vectors x with
v_j^T A x = 0 for j < i, the rows of R_i a basis of the integer vectors y with y^T A p_j = 0. At step i the reduced
matrix is Abar_i = R_i A H_i^T, and

1. integer t, w are found with t^T Abar_i w = gcd(Abar_i) (a quadratic Diophantine equation, section 6 of GRMA12);
2. v_i = R_i^T t, p_i = H_i^T w, and s_i = v_i^T A p_i = gcd(Abar_i);
3. H_{i+1} = G_i H_i and R_{i+1} = Gbar_i R_i, with G_i, Gbar_i integer bases of the null spaces of the row
   v_i^T A H_i^T and of the column R_i A p_i.

The process stops when Abar_i = 0. V = (v_1 ... v_r, R^T), U = (p_1 ... p_r, H^T). The proofs that V^T A U is
diagonal, that s_i | s_{i+1}, and that V, U are unimodular are lemma 5.1, corollary 5.1 and theorem 5.1 of GRMA12.

| Part | Origin |
|---|---|
| Algorithm 3: the two Abaffians, V, U, S | GRMA12, section 5 |
| Algorithm 5: first stage of the quadratic equation by integer ABS, with the choice of k_i | GRMA12, section 6.2 |
| null-space bases G_i, Gbar_i by the compact integer ABS step (`IntegerNullSpace`) | ours: GRMA12 uses its Algorithm 2 (extended integer ABS); both give a basis |
| check of the result of Algorithm 5 and fallback that always works | ours |
| LLL on the bases at each step, in place of step 6 of Algorithm 5 | ours |
| final check that V^T A U is the Smith form | ours |

Algorithm 4 of the paper (quadratic equation from a divisibility sequence) is not implemented: it needs the first
vector of a basis of the row lattice in divisibility form, which is itself a Smith-type computation.

## Findings

**The conjecture of Algorithm 5 is false.** The paper chooses the components of d = B y one at a time and conjectures
that the result has gcd(d) = gcd(B), supported by random tests. We checked it on 300,000 random matrices up to 4 x 4
with entries in [-6, 6], with the z given by Rosser's rule: it fails for 70 of 184,487 matrices of full row rank
(about 4 in 10,000) and for 820 of 113,830 with dependent rows (7 in 1,000). The smallest case found is

    B = [ 3 3 ; -3 3 ; 5 3 ],   gcd(B) = 1,

where the first step takes y = (0, 1), the second keeps it, and the third row is then dependent: d = (3, 3, 3).
With y = (1, 0) in the first step the result would be right, so the outcome depends on the free choice of z. A
full-rank example is B = [6 4 4; -4 -4 2; 6 -4 3], where it gives d = (2, 0, 10). The reason is that k_i is chosen
greedily, row by row, and the later rows cannot undo an earlier choice. Comparing with gcd(d_1, ..., d_{i-1})
instead of the last nonzero d_l does not help (tried: 69 and 817 failures).

The code therefore checks gcd(d) and, when it is wrong, builds y in a way that always works: the columns of B are
added one at a time to d with a multiplier k such that gcd(d + k b_j) = gcd(d, b_j). If b_j is not parallel to d, only
the finitely many primes that divide all the 2 x 2 minors of [d b_j] can exclude a residue of k, so such a k exists (in
practice k <= 3). If b_j is parallel to d, say d = alpha c and b_j = beta c, no k may exist (alpha = 4, beta = 6), and d
is replaced by u d + v b_j with u alpha + v beta = gcd(alpha, beta). The first version of this code missed that case and
did not end on B = [0 0 6; -6 -10 -2; 3 5 2]. In the tests the fallback was needed in 12 of 3,090 steps of the Smith form.

**Correctness.** 1,500 random matrices of every shape from 1 x 1 to 5 x 5, full rank and rank-deficient, some with
common factors: the divisors agree with the classical formula s_k = d_k / d_{k-1} (d_k = gcd of the k x k minors),
V and U have determinant +1 or -1 by cofactors, and V^T A U = S exactly. Example 7.1 of the paper gives the same
divisors (1, 1, 1).

**Speed and size of the numbers.** Random n x n matrices with entries in [-9, 9], one thread:

| n | ABS pure: ms (bits) | ABS + LLL: ms (bits) | FLINT `fmpz_mat_snf`: ms | PARI `matsnf`: ms (bits) |
|---|---|---|---|---|
| 5 | 0.23 (50) | 0.21 (30) | 0.021 | 0.31 (24) |
| 10 | 8.1 (340) | 7.9 (210) | 0.21 | 2.1 (63) |
| 15 | 104 (672) | 122 (663) | 0.25 | 2.6 (99) |
| 20 | 2,189 (3,192) | 2,094 (1,021) | 1.2 | 5.9 (157) |

(bits: largest entry of V and U; FLINT gives the diagonal only.) The diagonals are the same in all three. The ABS
algorithm is exact and simple, but its numbers grow fast: at n = 20 the entries of V and U have 1,000 to 3,000
bits against 157 for PARI, and it is 350 times slower than PARI and 1,800 times slower than FLINT, which works
modulo the determinant. GRMA12 compares only with Maple's `ismith` and only on the balance of the entries, not on
time. LLL on the two bases at each step makes the transformations three times smaller at n = 20 without changing
the time much. For more than about 10 unknowns FLINT or PARI should be preferred; the ABS form is useful when the
by-products (the two Abaffians, the search vectors) are wanted.

## Not done

* A C interface function (`absp_ismith`) and the bindings: they can follow the pattern of `absp_ihermite`.
* Algorithm 4 (divisibility sequence) and the growth control of step 6 of Algorithm 5 (factorizations of k).

// smith.hpp - Smith normal form of an integer matrix with the scaled extended integer ABS algorithm.
//
// THE PROBLEM
//   Every integer matrix A (m x n, any rank r) can be written as
//        V^T A U = S = diag(s_1, ..., s_r, 0, ..., 0),   s_1 | s_2 | ... | s_r,  s_i > 0,
//   with V (m x m) and U (n x n) integer and unimodular (|det| = 1).  The s_i (elementary divisors,
//   or invariant factors) are unique; V and U are not.  S tells at once the structure of the group
//   Z^m / A Z^n and, with V, whether A x = b has integer solutions for ANY b: write c = V^T b; then
//   A x = b is solvable over the integers if and only if s_i divides c_i for i <= r and c_i = 0 for
//   i > r, and x = U (c_1 / s_1, ..., c_r / s_r, q) for any integer q.
//
// SOURCE
//   [GRMA12] E. Golpar-Raboky, N. Mahdavi-Amiri, Diophantine quadratic equation and Smith normal form
//            using scaled extended integer Abaffy-Broyden-Spedicato algorithms, J. Optim. Theory Appl.
//            152 (2012) 75-96, doi:10.1007/s10957-011-9911-6.
//   Algorithm 3 (Smith form) and Algorithm 5 (quadratic equation) of that paper are implemented here.
//
// THE IDEA, FOR READERS WHO KNOW THE INTEGER ABS METHOD (diophantine.hpp)
//   The integer ABS method works on one side of A: an integer Abaffian H_i whose rows are a basis of
//   the integer vectors orthogonal to the rows processed so far.  The Smith form needs both sides at
//   once, so there are two Abaffians:
//        H_i  (n-i+1 rows of length n): a basis of the integer vectors x with v_j^T A x = 0, j < i
//        R_i  (m-i+1 rows of length m): a basis of the integer vectors y with y^T A p_j = 0, j < i
//   and the "reduced matrix" Abar_i = R_i A H_i^T, which is A seen from the two remaining subspaces.
//   At step i ([GRMA12], Algorithm 3):
//     1. find integer t, w with t^T Abar_i w = gcd(Abar_i)          (a quadratic Diophantine equation)
//     2. v_i = R_i^T t,  p_i = H_i^T w,  s_i = v_i^T A p_i = gcd(Abar_i)
//     3. H_{i+1} = G_i H_i, the rows of G_i a basis of the integer null space of the row v_i^T A H_i^T
//        R_{i+1} = Gbar_i R_i, the rows of Gbar_i a basis of the integer null space of (R_i A p_i)^T
//   until Abar_i = 0.  Then V = (v_1 ... v_r, R_{r+1}^T), U = (p_1 ... p_r, H_{r+1}^T).
//   Why it works ([GRMA12], lemma 5.1, corollary 5.1, theorem 5.1): v_i^T A p_j = 0 for i != j by
//   construction of the two Abaffians, so V^T A U is diagonal; gcd(Abar_i) divides every entry of
//   Abar_{i+1} = Gbar_i Abar_i G_i^T, so s_i | s_{i+1}; V and U are unimodular because the search
//   vectors together with an integer basis of the remaining null space are a basis of all Z^n.
//   The bases G_i and Gbar_i are computed by the compact integer ABS step (IntegerNullSpace), which is
//   an "extended integer ABS" algorithm in the sense of [GRMA12], section 4: it always returns a basis.
//
// THE QUADRATIC EQUATION t^T B w = gcd(B)  ([GRMA12], section 6)
//   It is solved in two stages: first an integer w with gcd(B w) = gcd(B), then t from the single
//   linear equation t^T (B w) = gcd(B w) (Rosser).  For the first stage the paper gives Algorithm 5:
//   an integer ABS run on B w = d in which each component d_i is chosen, among d_i = k delta_i + b_i^T w_i,
//   to make gcd(d_i, d_l) as small as possible (d_l the last nonzero component).  The paper proves
//   that this minimum is reached for some k in 0 .. |d_l| - 1 (by Dirichlet's theorem), but that the
//   result satisfies gcd(d) = gcd(B) is only a CONJECTURE, supported by its random tests.  Here the
//   result is checked; when the conjecture fails, w is built in a way that always works (below), and
//   the failure is counted in SmithForm::conjecture_failures so that it can be measured.
//   MEASURED (docs/SMITH_NORMAL_FORM.md): the conjecture is false.  With the z of Rosser's rule it fails
//   for about 4 in 10,000 random matrices of full row rank and 7 in 1,000 with dependent rows; the
//   smallest case found is B = [3 3; -3 3; 5 3], gcd(B) = 1, where it gives d = (3, 3, 3).  The
//   reason: k is chosen greedily row by row, and once the rank is reached the remaining components of
//   d are fixed.  Comparing with gcd(d_1 .. d_{i-1}) instead of d_l does not help (tried).
//
// WHAT IS OURS
//   * the safe fallback for the first stage: columns of B are added one at a time to d = B w with a
//     multiplier k chosen so that gcd(d + k b_j) = gcd(d, b_j).  If b_j is not parallel to d, only the
//     finitely many primes dividing all the 2 x 2 minors of [d b_j] can exclude a residue of k, so a k
//     exists and is found by trying k = 0, 1, 2, ...; if b_j is parallel to d no such k may exist, and
//     d is replaced by the Bezout combination u d + v b_j instead;
//   * Step 6 of Algorithm 5 (choosing among the factorizations k = lambda theta the one that gives
//     the shortest w) is replaced by an LLL reduction of the null-space bases (Reduction::EveryStep),
//     which keeps the numbers small in a different way;
//   * the final check that V^T A U is the diagonal Smith form (it costs one product).
#pragma once
#include <cstddef>
#include <stdexcept>
#include <utility>
#include <vector>

#include "bigint.hpp"
#include "diophantine.hpp"

namespace absla {

// ---- the quadratic Diophantine equation x^T B y = b ----------------------------------------------

struct QuadraticDiophantineResult {
    bool solvable = false;   // true if and only if gcd(B) divides b (corollary 2.4 of [GRMA12])
    IntegerVector x, y;      // x^T B y = b when solvable
    BigInt gcd;              // gcd of all the entries of B (0 if B = 0)
    bool conjecture_held = true;  // false if Algorithm 5 alone did not give gcd(B y) = gcd(B)
};

namespace detail {

inline BigInt gcd_of(const IntegerVector& v) {
    BigInt g;
    for (const BigInt& t : v) g = gcd(g, t);
    return g;
}

// [GRMA12], Algorithm 5, first stage: an integer y with d = B y, choosing each component of d so as to
// make gcd(d_i, d_l) minimal.  Uses the n x n Abaffian of [NM01] (update_integer_abaffian), as the paper.
inline IntegerVector quadratic_first_stage_abs(const IntegerMatrix& B, GcdRule rule) {
    const std::size_t n = B.cols;
    IntegerMatrix H = IntegerMatrix::identity(n);
    IntegerVector y(n), d;
    for (std::size_t i = 0; i < B.rows; ++i) {
        const IntegerVector a = B.row(i);
        const GcdCombination g = gcd_combination(multiply(H, a), rule);
        const BigInt c = dot(a, y);  // what d_i would be without moving y
        if (g.gcd.is_zero()) {      // dependent row: d_i is determined by the previous ones
            d.push_back(c);
            continue;
        }
        // Last nonzero component chosen so far.
        const BigInt* last = nullptr;
        for (std::size_t l = d.size(); l-- > 0;)
            if (!d[l].is_zero()) {
                last = &d[l];
                break;
            }
        BigInt k;
        if (last == nullptr) {
            // Nothing to compare with: take d_i = delta_i if c = 0 (then d_i = gcd of this row on the
            // remaining subspace), otherwise leave y unchanged.
            k = c.is_zero() ? BigInt(1) : BigInt(0);
        } else {
            // Smallest k in 0 .. |d_l| - 1 with gcd(k delta + c, d_l) = gcd(delta, c, d_l): it
            // exists ([GRMA12], corollary 6.2.1) because gcd(k delta + c, d_l) depends on k mod d_l.
            const BigInt target = gcd(gcd(g.gcd, c), *last), period = abs(*last);
            while (gcd(k * g.gcd + c, *last) != target) {
                k += BigInt(1);
                if (k >= period) throw std::logic_error("quadratic_first_stage_abs: no k found");
            }
        }
        d.push_back(k * g.gcd + c);
        if (!k.is_zero()) {
            const IntegerVector p = multiply(transpose(H), g.z);  // b_i^T p = delta
            subtract_multiple(y, -k, p);                           // y = y + k p
        }
        update_integer_abaffian(H, a, g.z);
    }
    return y;
}

// Our fallback for the first stage, always correct: add the columns of B one at a time.
inline IntegerVector quadratic_first_stage_columns(const IntegerMatrix& B) {
    IntegerVector y(B.cols), d(B.rows);
    for (std::size_t j = 0; j < B.cols; ++j) {
        IntegerVector b(B.rows);
        for (std::size_t i = 0; i < B.rows; ++i) b[i] = B(i, j);
        const BigInt target = gcd(gcd_of(d), gcd_of(b));
        if (target.is_zero()) continue;  // d = b = 0: nothing to add
        // Are d and b parallel (all 2 x 2 minors d_i b_l - d_l b_i zero)?  Then d = alpha c and
        // b = beta c for one primitive vector c, and gcd(d + k b) = |alpha + k beta|, which in general
        // never equals gcd(alpha, beta) (for example alpha = 4, beta = 6): the search over k below would
        // not end.  In that case d is replaced by u d + v b with u alpha + v beta = gcd(alpha, beta)
        // (Bezout), and y by u y + v e_j.  d = 0 is parallel too and gives u = 0, v = +-1.
        std::size_t piv = B.rows;  // a row with b_piv != 0
        for (std::size_t i = 0; i < B.rows && piv == B.rows; ++i)
            if (!b[i].is_zero()) piv = i;
        bool parallel = true;
        if (piv == B.rows) {
            parallel = false;  // b = 0: k = 0 keeps d, whose gcd is already the target
        } else {
            for (std::size_t i = 0; i < B.rows && parallel; ++i)
                if (!(d[i] * b[piv] - d[piv] * b[i]).is_zero()) parallel = false;
        }
        if (parallel) {
            // c = b / gcd(b) is primitive; beta = gcd(b) and alpha = d_piv / c_piv (exact, since d = alpha c).
            const BigInt beta = gcd_of(b);
            const BigInt c_piv = b[piv] / beta;
            const BigInt alpha = d[piv] / c_piv;
            const GcdCombination g = gcd_combination(IntegerVector{alpha, beta});
            const BigInt& u = g.z[0];
            const BigInt& v = g.z[1];
            IntegerVector e(B.rows);
            subtract_multiple(e, -u, d);
            subtract_multiple(e, -v, b);
            for (BigInt& t : y) t *= u;
            y[j] = v;
            d = std::move(e);
            continue;
        }
        // Not parallel.  For a prime p that does not divide target at most one residue of k makes p
        // divide all of d + k b, and only the finitely many primes dividing every 2 x 2 minor can do so;
        // so a good k exists (Chinese remainder theorem), and in practice it is small (k <= 3 almost always).
        for (BigInt k;; k += BigInt(1)) {
            IntegerVector e = d;
            subtract_multiple(e, -k, b);
            if (gcd_of(e) == target) {
                d = std::move(e);
                y[j] = k;
                break;
            }
        }
    }
    return y;
}

}  // namespace detail

// Integer x, y with x^T B y = b ([GRMA12], Algorithm 5 with our check and fallback).
inline QuadraticDiophantineResult solve_quadratic_diophantine(const IntegerMatrix& B, const BigInt& b,
                                                              GcdRule rule = GcdRule::Rosser) {
    QuadraticDiophantineResult r;
    r.gcd = detail::gcd_of(B.data);
    if (r.gcd.is_zero()) {  // B = 0: only b = 0 is possible, with any x and y
        r.solvable = b.is_zero();
        r.x = IntegerVector(B.rows);
        r.y = IntegerVector(B.cols);
        return r;
    }
    if (!(b % r.gcd).is_zero()) return r;
    r.solvable = true;
    r.y = detail::quadratic_first_stage_abs(B, rule);
    IntegerVector d = multiply(B, r.y);
    if (detail::gcd_of(d) != r.gcd) {
        r.conjecture_held = false;
        r.y = detail::quadratic_first_stage_columns(B);
        d = multiply(B, r.y);
    }
    // Second stage: x^T d = gcd(d) = gcd(B), then scale to b.
    GcdCombination g = gcd_combination(d, rule);
    if (g.gcd.is_zero()) throw std::logic_error("solve_quadratic_diophantine: B y = 0");
    const BigInt scale = b / g.gcd;
    for (BigInt& t : g.z) t *= scale;
    r.x = std::move(g.z);
    return r;
}

// ---- Smith normal form ---------------------------------------------------------------------------

struct SmithForm {
    IntegerMatrix V, U;              // unimodular, m x m and n x n, with V^T A U = S
    IntegerMatrix S;                 // m x n, diagonal
    std::vector<BigInt> diagonal;    // s_1 | s_2 | ... | s_rank, all positive
    std::size_t rank = 0;
    std::size_t conjecture_failures = 0;  // steps where Algorithm 5 alone did not solve the quadratic equation
    std::size_t largest_bits = 0;    // size of the largest entry of the reduced matrices Abar_i
};

struct SmithOptions {
    GcdRule gcd_rule = GcdRule::Rosser;
    // Reduction of the two null-space bases at every step (see diophantine.hpp).  EveryStep keeps
    // the entries of V and U small; None is the pure method of the paper.
    Reduction reduction = Reduction::EveryStep;
};

namespace detail {

// Rows of `basis` (k rows of length len) combined: result row j = sum_l G(j, l) basis[l], where the rows of G are
// a basis of the integer null space of the row vector r (length k).
inline std::vector<IntegerVector> restrict_basis(const std::vector<IntegerVector>& basis, const IntegerVector& r,
                                                 const SmithOptions& options) {
    IntegerNullSpace G(r.size(), options.gcd_rule, options.reduction);
    IntegerVector p;
    BigInt delta;
    G.add(r, p, delta);  // r != 0 here, so it is always independent
    std::vector<IntegerVector> out;
    for (const IntegerVector& g : G.basis()) {
        IntegerVector row(basis.empty() ? 0 : basis[0].size());
        for (std::size_t l = 0; l < g.size(); ++l) subtract_multiple(row, -g[l], basis[l]);
        out.push_back(std::move(row));
    }
    return out;
}

}  // namespace detail

// [GRMA12], Algorithm 3 (SNF-SEIABS), with H_1 = I and R_1 = I.
inline SmithForm smith_normal_form(const IntegerMatrix& A, const SmithOptions& options = {}) {
    const std::size_t m = A.rows, n = A.cols;
    std::vector<IntegerVector> R, H;  // the two Abaffians, as lists of rows
    for (std::size_t i = 0; i < m; ++i) R.push_back(IntegerMatrix::identity(m).row(i));
    for (std::size_t i = 0; i < n; ++i) H.push_back(IntegerMatrix::identity(n).row(i));
    std::vector<IntegerVector> v_list, p_list;
    SmithForm f;
    while (!R.empty() && !H.empty()) {
        // Abar = R A H^T, computed as R (A H^T) with the columns A h_j.
        std::vector<IntegerVector> AH;  // AH[j] = A h_j
        for (const IntegerVector& h : H) AH.push_back(multiply(A, h));
        IntegerMatrix Abar(R.size(), H.size());
        for (std::size_t i = 0; i < R.size(); ++i)
            for (std::size_t j = 0; j < H.size(); ++j) Abar(i, j) = dot(R[i], AH[j]);
        f.largest_bits = std::max(f.largest_bits, max_bits(Abar.data));
        QuadraticDiophantineResult q = solve_quadratic_diophantine(Abar, detail::gcd_of(Abar.data), options.gcd_rule);
        if (q.gcd.is_zero()) break;  // Abar = 0: the rank is reached
        if (!q.conjecture_held) ++f.conjecture_failures;
        // v = R^T t, p = H^T w.
        IntegerVector v(m), p(n);
        for (std::size_t i = 0; i < R.size(); ++i) subtract_multiple(v, -q.x[i], R[i]);
        for (std::size_t j = 0; j < H.size(); ++j) subtract_multiple(p, -q.y[j], H[j]);
        // Row v^T A H^T = t^T Abar, and column R A p = Abar w.
        IntegerVector row(H.size()), column;
        for (std::size_t j = 0; j < H.size(); ++j) {
            BigInt s;
            for (std::size_t i = 0; i < R.size(); ++i) s += q.x[i] * Abar(i, j);
            row[j] = s;
        }
        column = multiply(Abar, q.y);
        H = detail::restrict_basis(H, row, options);
        R = detail::restrict_basis(R, column, options);
        f.diagonal.push_back(q.gcd);
        v_list.push_back(std::move(v));
        p_list.push_back(std::move(p));
    }
    f.rank = f.diagonal.size();
    // V = (v_1 ... v_r, R^T), U = (p_1 ... p_r, H^T), by columns.
    f.V = IntegerMatrix(m, m);
    f.U = IntegerMatrix(n, n);
    for (std::size_t j = 0; j < m; ++j) {
        const IntegerVector& c = j < f.rank ? v_list[j] : R[j - f.rank];
        for (std::size_t i = 0; i < m; ++i) f.V(i, j) = c[i];
    }
    for (std::size_t j = 0; j < n; ++j) {
        const IntegerVector& c = j < f.rank ? p_list[j] : H[j - f.rank];
        for (std::size_t i = 0; i < n; ++i) f.U(i, j) = c[i];
    }
    f.S = multiply(multiply(transpose(f.V), A), f.U);
    // Check: S diagonal with the s_i found ([GRMA12], theorem 5.1).
    for (std::size_t i = 0; i < m; ++i)
        for (std::size_t j = 0; j < n; ++j) {
            const BigInt expected = (i == j && i < f.rank) ? f.diagonal[i] : BigInt(0);
            if (f.S(i, j) != expected) throw std::logic_error("smith_normal_form: V^T A U is not the Smith form");
        }
    return f;
}

}  // namespace absla

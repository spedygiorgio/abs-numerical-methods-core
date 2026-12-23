// banded.hpp - systems whose matrix has all its nonzeros near the diagonal, by the implicit LX algorithm with a
// MOVING WINDOW: O(n kl ku) operations and O(n ku) memory instead of O(n^2) and more.
//
// =============================================================================================
// THE PROBLEM
// =============================================================================================
// a_ij = 0 unless  i - kl <= j <= i + ku.  The implicit LX algorithm (implicit_lx.hpp) computes
//        s = H_i a_i ,   k = pivot column ,   p_i = H_i^T e_k ,   x <- x - p_i (a_i^T x - b_i) / s_k ,
//        H_{i+1} = H_i - s p_i^T / s_k .
// Even if A is banded the search directions p_i fill up (they are the columns of U^{-1}): for a tridiagonal matrix
// they have n^2/2 nonzeros.  This is why sparse_lx.hpp is slow on bands.
//
// =============================================================================================
// THE WINDOW
// =============================================================================================
// Call a column USED if it has been a pivot, FREE otherwise.
//   1. Equation i sees the columns i-kl .. i+ku only.  So of the matrix H only these columns matter for s = H a_i and
//      for a_i^T x, and the older ones can be forgotten: no later equation touches them.
//   2. Row r of H, for a column r not yet reached (r > i+ku), is still the row of the identity.  So only the rows of
//      the free columns already reached are needed.  At the start of step i they are  (i+ku) - (i-1) = ku+1 :
//      each equation brings in one column and uses one, WHATEVER the pivots are.
// The part of H to keep has therefore ku+1 rows and kl+ku+1 columns, and its size does not depend on n.
//
// THE SOLUTION is found without the forgotten part.  When k becomes a pivot the general solution of the first i
// equations, in terms of the free columns r, is (row k of  x_{i+1} + H_{i+1}^T q):
//        x_k = y_i - sum_r f_r x_r ,       y_i = -(a_i^T x - b_i) / s_k ,     f_r = s_r / s_k .
// These are at most ku numbers for each equation: they are stored, and at the end the x_k are computed in the reverse order.
//
// The numbers f are the rows of the U of a band LU factorisation with pivots by columns, divided by the pivots.  L is
// never computed, because x is updated together with H.  With pivoting LAPACK's dgbsv needs kl more diagonals for the
// fill-in and stores L; here nothing is added, but another right-hand side needs the whole work again.
//
// Redundant equations are recognised as in the other methods; the free column that they leave stays in the window, which
// grows by one row, until no equation can touch it any more.
//
// solve_tridiagonal() is the same method with kl = ku = 1, written for scalars.
//
// The reports of Bodon on banded systems with ABS methods (1992; CERFACS TR/PA/93/13) are not available to us: this is
// our derivation from the definition of the algorithm, and may differ from theirs.
// =============================================================================================
#pragma once
#include <algorithm>
#include <utility>

#include "matrix.hpp"

namespace absla {

// A matrix with kl diagonals below the main one and ku above.  Row i is stored in kl+ku+1 consecutive places,
// first the element of column i-kl.  The places outside the matrix are not used.
struct BandMatrix {
    std::size_t rows = 0, cols = 0, kl = 0, ku = 0;
    Vector data;
    BandMatrix() = default;
    BandMatrix(std::size_t m, std::size_t n, std::size_t lower, std::size_t upper)
        : rows(m), cols(n), kl(lower), ku(upper), data(m * (lower + upper + 1), 0.0) {}
    bool inside(std::size_t i, std::size_t j) const { return i < rows && j < cols && j + kl >= i && j <= i + ku; }
    // Only for (i, j) in the band.
    double& operator()(std::size_t i, std::size_t j) { return data[i * (kl + ku + 1) + (j + kl - i)]; }
    double operator()(std::size_t i, std::size_t j) const { return data[i * (kl + ku + 1) + (j + kl - i)]; }
    std::size_t first(std::size_t i) const { return i > kl ? i - kl : 0; }           // columns of row i: first ..
    std::size_t last(std::size_t i) const { return std::min(i + ku + 1, cols); }     // .. last - 1
};

inline Vector matvec(const BandMatrix& A, const Vector& x) {
    if (x.size() != A.cols) throw std::invalid_argument("absla::matvec: size of x != cols of A");
    Vector y(A.rows, 0.0);
    for (std::size_t i = 0; i < A.rows; ++i)
        for (std::size_t j = A.first(i); j < A.last(i); ++j) y[i] += A(i, j) * x[j];
    return y;
}

struct BandedOptions {
    double dep_tol = 1e-11;      // an equation is dependent if its new part is below dep_tol times its size
    double res_tol = 1e-8;       // a dependent equation is satisfied
};

struct BandedResult {
    Vector x;                                  // one solution; the free unknowns are 0
    std::size_t rank = 0;
    bool compatible = true;
    std::vector<std::size_t> dependent_rows;   // redundant equations (or the contradictory one)
};

// A x = b, A banded of any shape.
inline BandedResult solve_banded(const BandMatrix& A, const Vector& b, BandedOptions opt = {}) {
    if (b.size() != A.rows) throw std::invalid_argument("absla::solve_banded: size of b != rows of A");
    const std::size_t m = A.rows, n = A.cols, width = A.kl + A.ku + 1;
    BandedResult res;
    res.x.assign(n, 0.0);

    // The window.  Column j of H is in W[(j % width) * stride ..]; its element 0 is x_j (the basic solution so far),
    // the element 1+q belongs to the free column that occupies slot q.  In this way x is updated like the rows of H.
    std::size_t slots = std::min(A.ku + 1, std::max<std::size_t>(n, 1)), stride = slots + 1;
    std::vector<double> W(width * stride, 0.0), s(stride), f(stride);
    std::vector<std::size_t> vacant;                          // slots without a column
    for (std::size_t q = slots; q-- > 0;) vacant.push_back(q);
    std::vector<std::size_t> column(slots, 0);                // slot -> its column

    // What is needed at the end, for each independent equation: the pivot column and its slot, y, and f (all the slots).
    struct Step { std::size_t column, slot, begin, slots; double y; };
    std::vector<Step> steps;
    std::vector<double> multipliers;
    std::vector<std::pair<std::size_t, std::size_t>> dropped; // (number of steps done, slot): free columns given up
    steps.reserve(std::min(m, n));
    multipliers.reserve(std::min(m, n) * slots);

    double largest_x = 0;                                     // of the basic solutions, for the test of compatibility
    std::size_t reached = 0, used_end = 0;                    // columns in the window; 1 + the last used column
    for (std::size_t i = 0; i < m; ++i) {
        const std::size_t begin = A.first(i), end = A.last(i);
        if (begin >= end) {                                   // below the last column: 0 = b_i
            res.dependent_rows.push_back(i);
            if (b[i] != 0.0) { res.compatible = false; break; }
            continue;
        }
        // ---- the new columns enter as rows of the identity -------------------------------------------------
        for (; reached < end; ++reached) {
            if (vacant.empty()) {
                // A redundant equation has left one free column too many.  If none can be dropped, one slot more.
                for (std::size_t q = 0; q < slots && vacant.empty(); ++q) {
                    bool zero = column[q] < begin;
                    for (std::size_t j = begin; zero && j < reached; ++j) zero = W[(j % width) * stride + 1 + q] == 0.0;
                    if (zero) {                               // no later equation sees it: it remains free, x = 0
                        vacant.push_back(q);
                        dropped.push_back({steps.size(), q});
                    }
                }
                if (vacant.empty()) {
                    std::vector<double> wider(width * (stride + 1), 0.0);
                    for (std::size_t j = 0; j < width; ++j)
                        std::copy_n(W.begin() + std::ptrdiff_t(j * stride), stride, wider.begin() + std::ptrdiff_t(j * (stride + 1)));
                    W.swap(wider);
                    vacant.push_back(slots++);
                    ++stride;
                    s.resize(stride);
                    f.resize(stride);
                    column.push_back(0);
                }
            }
            double* w = W.data() + (reached % width) * stride;
            std::fill(w, w + stride, 0.0);
            const std::size_t q = vacant.back();
            vacant.pop_back();
            column[q] = reached;
            w[1 + q] = 1.0;
        }
        // ---- s = H a,  and  a^T x - b  in the element 0 --------------------------------------------------------
        const double* a = &A.data[i * width] + (begin + A.kl - i);        // a[j - begin]
        std::fill(s.begin(), s.end(), 0.0);
        s[0] = -b[i];
        double size = 0;
        const std::size_t dense = std::max(begin, std::min(used_end, end));  // from here on no column is used:
        for (std::size_t j = begin; j < end; ++j) size = std::max(size, std::fabs(a[j - begin]));
        for (std::size_t j = begin; j < dense; ++j) {
            const double t = a[j - begin];
            const double* w = W.data() + (j % width) * stride;
            for (std::size_t q = 0; q < stride; ++q) s[q] += t * w[q];
        }
        for (std::size_t q = 0; q < slots; ++q)                              // the columns are those of the identity
            if (column[q] >= dense && column[q] < end) s[1 + q] += a[column[q] - begin];
        // ---- pivot: the largest element -------------------------------------------------------------------------
        std::size_t at = 0;
        double largest = 0;
        for (std::size_t q = 1; q < stride; ++q)
            if (!(std::fabs(s[q]) <= largest)) largest = std::fabs(s[q]), at = q;
        if (!std::isfinite(largest) || !std::isfinite(s[0]))
            throw std::invalid_argument("absla::solve_banded: NaN, infinity or overflow");
        if (at == 0 || !(largest > opt.dep_tol * size)) {      // at = 0: a zero row, whatever dep_tol is
            res.dependent_rows.push_back(i);
            if (!detail::equation_holds(s[0], std::fabs(b[i]), size, largest_x, opt.res_tol)) { res.compatible = false; break; }
            continue;
        }
        const std::size_t k = column[at - 1];
        for (std::size_t q = 0; q < stride; ++q) f[q] = s[q] / s[at];
        steps.push_back({k, at - 1, multipliers.size(), slots, -f[0]});
        multipliers.insert(multipliers.end(), f.begin() + 1, f.end());
        largest_x = std::max(largest_x, std::fabs(f[0]));
        // ---- H <- H - s p^T / s_k,  x <- x - p (a^T x - b) / s_k ;   p_j is the element `at` of column j --------------
        for (std::size_t j = begin; j < dense; ++j) {
            double* w = W.data() + (j % width) * stride;
            const double p = w[at];
            if (p == 0.0) continue;                          // j is free, or not touched
            for (std::size_t q = 0; q < stride; ++q) w[q] -= p * f[q];
            w[at] = 0.0;                                     // the slot is vacant now
        }
        if (k >= begin) {                                    // an older column is out of the window, and its place is taken
            double* w = W.data() + (k % width) * stride;
            for (std::size_t q = 0; q < stride; ++q) w[q] = -f[q];
            w[at] = 0.0;
        }
        used_end = std::max(used_end, k + 1);
        vacant.push_back(at - 1);
    }
    res.rank = steps.size();

    // ---- x_k = y - sum f_r x_r, from the last equation to the first ------------------------------------------------
    // value[q]: x of the column that was in slot q at that step.  The columns free at the end have x = 0.
    std::vector<double> value(slots, 0.0);
    for (std::size_t t = steps.size(); t-- > 0;) {
        for (; !dropped.empty() && dropped.back().first > t; dropped.pop_back()) value[dropped.back().second] = 0.0;
        const Step& e = steps[t];
        const double* g = multipliers.data() + e.begin;
        double x = e.y;
        value[e.slot] = 0.0;                                 // its next column, not in this equation
        for (std::size_t q = 0; q < e.slots; ++q) x -= g[q] * value[q];
        res.x[e.column] = value[e.slot] = x;
    }
    return res;
}

// A x = b, A square and tridiagonal: lower (n-1 elements), diagonal (n), upper (n-1).
// The window has two free columns: `r`, left by the previous equations, and i+1, just arrived.  Of the row r of H only the
// elements on the columns i-1 and i are needed (h1, h0), and of x the same two (x1, x0).
inline BandedResult solve_tridiagonal(const Vector& lower, const Vector& diagonal, const Vector& upper, const Vector& b,
                                      BandedOptions opt = {}) {
    const std::size_t n = diagonal.size();
    if (b.size() != n || (n > 0 && (lower.size() != n - 1 || upper.size() != n - 1)))
        throw std::invalid_argument("absla::solve_tridiagonal: sizes of the diagonals or of b");
    BandedResult res;
    if (n == 0) return res;
    // Step i:  x_pivot = y - f x_other.  The y are kept in res.x, where the solution takes their place at the end.
    res.x.resize(n);
    Vector multiplier(n);
    std::vector<unsigned char> kept(n);                      // the pivot is i+1, and r remains free
    double h1 = 0, h0 = 1, x1 = 0, x0 = 0;                   // at the first equation r = 0
    std::size_t i = 0;
    for (; i < n; ++i) {
        const double l = i > 0 ? lower[i - 1] : 0.0, d = diagonal[i], u = i + 1 < n ? upper[i] : 0.0;
        const double s = l * h1 + d * h0, v = l * x1 + d * x0 - b[i];
        const double as = std::fabs(s), au = std::fabs(u);
        const double size = std::max(std::max(std::fabs(l), std::fabs(d)), au);
        // A dependent equation (or NaN) is left to the general method.
        if (!(std::max(as, au) > opt.dep_tol * size) || !std::isfinite(as + au + std::fabs(v))) break;
        if (as >= au) {                                      // pivot r; the column i+1 becomes the free one
            const double q = 1.0 / s, f = u * q, y = -v * q;
            res.x[i] = y, multiplier[i] = f;
            x1 = x0 + y * h0, x0 = 0;
            h1 = -f * h0, h0 = 1;
        } else {                                             // pivot i+1; r remains
            const double q = 1.0 / u, f = s * q, y = -v * q;
            res.x[i] = y, multiplier[i] = f;
            kept[i] = 1;
            x1 = x0, x0 = y;
            h1 = h0, h0 = -f;
        }
    }
    if (i < n) {
        BandMatrix A(n, n, 1, 1);
        for (std::size_t j = 0; j < n; ++j) {
            A(j, j) = diagonal[j];
            if (j > 0) A(j, j - 1) = lower[j - 1];
            if (j + 1 < n) A(j, j + 1) = upper[j];
        }
        return solve_banded(A, b, opt);
    }
    res.rank = n;
    // In reverse order.  The pivot of step t is the column t+1 (kept) or r.
    double other = 0;                                        // value of the column that is free after step i
    for (std::size_t t = n; t-- > 0;) {
        const double x = res.x[t] - multiplier[t] * other;    // the pivot
        if (kept[t]) res.x[t + 1] = x;                       // other = x_r, does not change
        else other = x;                                      // it was r, and it is free before step t
        if (t == 0 || !kept[t - 1]) res.x[t] = other;        // column t entered as the free one at step t-1: r = t
    }
    return res;
}

}  // namespace absla

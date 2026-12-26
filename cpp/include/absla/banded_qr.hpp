// banded_qr.hpp - least squares and minimum norm solutions when every row of A has its nonzeros close together (band matrices,
// splines, difference equations), by orthogonal transformations, in O((m + n) w^2) operations and O(n w) memory, w = the width.
//
//        least_squares_banded(A, b)     min ||A x - b||;  of all the solutions, if the rank is deficient, the one of minimum norm
//        minimum_norm_banded(A, b)      min ||x||  with  A x = b
//
// A is a SparseMatrix of any shape and rank.  Any pattern is accepted, but the work is small only for a band or a staircase.
//
// =============================================================================================
// THE ABS METHODS, AND WHY THEY ARE NOT USED AS THEY ARE
// =============================================================================================
// Two members of the ABS class solve these problems (Abaffy 1991, chapters 4 and 5; subclasses.hpp has the dense versions):
//   * implicit QR,  v_i = A p_i,  z_i = w_i = e_i:  the vectors A p_i are orthogonal and P = (p_1, ..., p_n) = R^{-1} D, with
//     A = Q R the usual QR factorisation and D diagonal;
//   * Huang,  z_i = w_i = a_i:  the p_i are the rows of A orthogonalised, P = A^T L^{-T} D', with A = L Q^T.
// The memory for a band is small: 2q vectors for implicit QR, a window of H of order kl+ku+1 for Huang, because the later equations
// touch only that part (see banded.hpp).  But the matrices P fill up, and what is left in the window is not enough to repeat the
// orthogonalisation ("modified Huang"):
//   * implicit QR in the window sees A only through the products A^T (A p_i): it is a factorisation of A^T A, with the errors of
//     the normal equations;
//   * Huang in the window takes the pivots a^T H a, differences of nearly equal numbers when A is ill-conditioned.
// examples/benchmark_banded_qr.cpp measures both.  Huang is as accurate as the method below up to cond(A) = 1e7 and 100 times less for
// 1e9; the normal equations lose twice the digits in least squares, and stop at cond(A) = 1e8.
//
// =============================================================================================
// THE METHOD
// =============================================================================================
// The same triangular matrix R (= L^T for A^T) is computed from the ROWS of the matrix with Householder reflections: the sequential QR
// factorisation of band matrices of Lawson and Hanson (1974, chapter 27).  Row by row R has at most w elements, a new row changes at
// most w rows of R.  The rows are sorted by their first column and taken in small blocks.
//   least squares     the same reflections are applied to b, then  R x = Q^T b.
//   minimum norm      A^T = Q R:  R^T z = b,  x = Q z.  This is the method of Huang with H = I - Q Q^T kept as a product of
//                     reflections.  They are stored: about w numbers for each column of A.
//   deficient rank    a pivot |r_jj| <= tol ||column j|| is put to zero, and the rest of its row is eliminated with the rows that
//                     follow.  What remains is a staircase with independent rows.  Without exchanges of columns a matrix can be almost
//                     singular and have no small pivot: then the rank is overestimated, as in the other methods without exchanges.
//
// C. L. Lawson, R. J. Hanson, Solving Least Squares Problems, Prentice-Hall 1974.
// J. Abaffy, ABS algorithms for sparse linear systems, in E. Spedicato (ed.), NATO ASI F77, Springer 1991, pp. 111-131.
// =============================================================================================
#pragma once
#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>
#include <vector>

#include "matrix.hpp"
#include "sparse.hpp"

namespace absla {

struct BandedQrOptions {
    double dep_tol = 1e-11;       // a column is a combination of the previous ones if its new part is below dep_tol times its size
    double res_tol = 1e-8;        // minimum norm: an equation is satisfied
};

struct BandedQrResult {
    Vector x;
    std::size_t rank = 0;
    double residual_norm = 0;     // ||A x - b||
    bool compatible = true;       // minimum norm: all the equations hold within res_tol.  Always true for least squares
};

namespace detail {

inline SparseMatrix transpose(const SparseMatrix& A) {
    SparseMatrix T;
    T.rows = A.cols, T.cols = A.rows;
    T.row_ptr.assign(A.cols + 1, 0);
    T.col.resize(A.nnz()), T.val.resize(A.nnz());
    for (std::size_t j : A.col) ++T.row_ptr[j + 1];
    std::partial_sum(T.row_ptr.begin(), T.row_ptr.end(), T.row_ptr.begin());
    std::vector<std::size_t> next(T.row_ptr.begin(), T.row_ptr.end() - 1);
    for (std::size_t i = 0; i < A.rows; ++i)
        for (std::size_t q = A.row_ptr[i]; q < A.row_ptr[i + 1]; ++q) {
            const std::size_t p = next[A.col[q]]++;
            T.col[p] = i, T.val[p] = A.val[q];
        }
    return T;
}

// R of A = Q R, and Q^T b.  Row j of R has the columns j .. end[j] - 1, stored from start[j]; it is empty if pivot[j] is false.
struct BandedR {
    std::size_t n = 0, rank = 0;
    std::vector<std::size_t> end, start;
    Vector value, rhs;                         // rhs has n elements
    std::vector<unsigned char> pivot;
    double left = 0;                           // norm of the rest of Q^T b: the residual of the least squares problem

    // Q, if it is wanted.  It acts on n + m numbers: those of the rows of R (which are 0 at the start) and those of the rows of A.
    struct Reflection { std::size_t j, row, count, begin; double t; };       // of the row j of R and of A's order[row], order[row+1] ..
    struct Rotation { std::size_t j, k; double cs, sn; };                    // of the rows j and k of R (deficient rank)
    std::vector<std::size_t> order;            // the rows of A not empty, by first column
    std::vector<Reflection> reflections;
    std::vector<Rotation> rotations;
    Vector vectors;

    double* row(std::size_t j) { return value.data() + start[j]; }              // the element 0 is r_jj
    const double* row(std::size_t j) const { return value.data() + start[j]; }

    // b can be null.
    BandedR(const SparseMatrix& A, const Vector* b, double tol, bool keep_q) : n(A.cols), end(A.cols), start(A.cols + 1, 0), pivot(A.cols, 1) {
        const std::size_t m = A.rows;
        // First and last column of each row, and the order by first column.  Empty rows are left out.
        std::vector<std::size_t> first(m, n), last(m, 0);
        for (std::size_t i = 0; i < m; ++i) {
            for (std::size_t q = A.row_ptr[i]; q < A.row_ptr[i + 1]; ++q)
                first[i] = std::min(first[i], A.col[q]), last[i] = std::max(last[i], A.col[q] + 1);
            if (first[i] < last[i]) order.push_back(i);
            else if (b) left = std::hypot(left, (*b)[i]);
        }
        std::sort(order.begin(), order.end(), [&](std::size_t i, std::size_t k) {
            return first[i] != first[k] ? first[i] < first[k] : last[i] != last[k] ? last[i] < last[k] : i < k;
        });
        // Row j of R ends where the longest row begun up to there ends.
        for (std::size_t j = 0; j < n; ++j) end[j] = j + 1;
        for (std::size_t i : order) end[first[i]] = std::max(end[first[i]], last[i]);
        for (std::size_t j = 1; j < n; ++j) end[j] = std::max(end[j], end[j - 1]);
        for (std::size_t j = 0; j < n; ++j) start[j + 1] = start[j] + (end[j] - j);
        value.assign(start[n], 0.0);
        rhs.assign(n, 0.0);

        Vector size(n, 0.0);                   // norms of the columns
        for (std::size_t q = 0; q < A.nnz(); ++q) size[A.col[q]] = std::hypot(size[A.col[q]], A.val[q]);

        // ---- the rows, in blocks ----------------------------------------------------------------------------------
        constexpr std::size_t block = 16;
        Vector buffer, c(block), v(block), w;
        for (std::size_t at = 0; at < order.size();) {
            const std::size_t low = first[order[at]], count = std::min(block, order.size() - at);
            std::size_t high = 0;
            for (std::size_t k = 0; k < count; ++k) high = std::max(high, last[order[at + k]]);
            // The rows of the block, dense, in the columns low .. high - 1.  R can be longer than they are: they fill up to there.
            high = std::max(high, end[first[order[at + count - 1]]]);
            const std::size_t length = high - low;
            buffer.assign(count * length, 0.0);
            for (std::size_t k = 0; k < count; ++k) {
                const std::size_t i = order[at + k];
                for (std::size_t q = A.row_ptr[i]; q < A.row_ptr[i + 1]; ++q) buffer[k * length + (A.col[q] - low)] = A.val[q];
                c[k] = b ? (*b)[i] : 0.0;
            }
            std::size_t active = 0;            // rows already begun
            for (std::size_t j = low; j < n && j < high; ++j) {
                while (active < count && first[order[at + active]] <= j) ++active;
                // The reflection that puts to zero column j of the block, with r_jj:  I - t (1, v)(1, v)^T.
                double* r = row(j);
                for (std::size_t k = 0; k < active; ++k) v[k] = buffer[k * length + (j - low)];
                const double below = norm(v.data(), active);
                if (below == 0.0) continue;
                const double total = std::hypot(r[0], below), beta = r[0] > 0 ? -total : total, t = (beta - r[0]) / beta;
                for (std::size_t k = 0; k < active; ++k) v[k] /= r[0] - beta;
                if (keep_q) {
                    reflections.push_back({j, at, active, vectors.size(), t});
                    vectors.insert(vectors.end(), v.begin(), v.begin() + std::ptrdiff_t(active));
                }
                const std::size_t width = std::min(end[j], high) - j;     // the block has nothing after `high`, and R neither
                w.assign(r, r + width);
                double wb = rhs[j];
                for (std::size_t k = 0; k < active; ++k) {
                    const double* a = buffer.data() + k * length + (j - low);
                    const double f = v[k];
                    if (f == 0.0) continue;
                    for (std::size_t q = 1; q < width; ++q) w[q] += f * a[q];
                    wb += f * c[k];
                }
                for (std::size_t q = 1; q < width; ++q) w[q] *= t, r[q] -= w[q];
                wb *= t, rhs[j] -= wb;
                r[0] = beta;
                for (std::size_t k = 0; k < active; ++k) {
                    double* a = buffer.data() + k * length + (j - low);
                    const double f = v[k];
                    if (f == 0.0) continue;
                    for (std::size_t q = 1; q < width; ++q) a[q] -= f * w[q];
                    c[k] -= f * wb;
                }
            }
            for (std::size_t k = 0; k < count; ++k) left = std::hypot(left, c[k]);
            at += count;
        }
        for (double t : value)
            if (!std::isfinite(t)) throw std::invalid_argument("absla::banded_qr: NaN, infinity or overflow");

        // ---- deficient rank ----------------------------------------------------------------------------------------
        Vector rest;
        for (std::size_t j = 0; j < n; ++j) {
            if (std::fabs(row(j)[0]) > tol * size[j]) { ++rank; continue; }
            pivot[j] = 0;
            rest.assign(row(j), row(j) + (end[j] - j));
            std::fill(row(j), row(j) + (end[j] - j), 0.0);
            double beta = rhs[j];
            rhs[j] = 0;
            for (std::size_t k = j + 1; k < end[j]; ++k) {                 // rotations with the rows k of R
                double* r = row(k);
                const double g = rest[k - j], total = std::hypot(r[0], g);
                if (g == 0.0) continue;
                const double cs = r[0] / total, sn = g / total;
                if (keep_q) rotations.push_back({j, k, cs, sn});
                for (std::size_t q = k; q < end[j]; ++q) {
                    const double x = r[q - k], y = rest[q - j];
                    r[q - k] = cs * x + sn * y, rest[q - j] = cs * y - sn * x;
                }
                for (std::size_t q = end[j]; q < end[k]; ++q) {            // the row becomes as long as row k
                    rest.push_back(-sn * r[q - k]);
                    r[q - k] *= cs;
                }
                const double x = rhs[k];
                rhs[k] = cs * x + sn * beta, beta = cs * beta - sn * x;
                // The loop must go on to the end of the longer row.
                if (end[k] > end[j]) end[j] = end[k];
            }
            left = std::hypot(left, beta);
            end[j] = j;                                                      // empty; its place in `value` is lost
        }
    }
    // R x = c, with x_j = 0 where there is no pivot.
    Vector solve(const Vector& c) const {
        Vector x(n, 0.0);
        for (std::size_t j = n; j-- > 0;) {
            if (!pivot[j]) continue;
            x[j] = (c[j] - dot(row(j) + 1, x.data() + j + 1, end[j] - j - 1)) / row(j)[0];
        }
        return x;
    }
    // R^T z = c, the equations without a pivot left out.
    Vector solve_transposed(Vector c) const {
        for (std::size_t j = 0; j < n; ++j) {
            if (!pivot[j]) { c[j] = 0; continue; }
            const double z = c[j] /= row(j)[0];
            const double* r = row(j);
            for (std::size_t k = j + 1; k < end[j]; ++k) c[k] -= z * r[k - j];
        }
        return c;
    }
    // The part of  Q (z, 0)  on the m rows of A.
    Vector times_q(Vector z, std::size_t m) const {
        Vector x(m, 0.0);
        for (std::size_t q = rotations.size(); q-- > 0;) {
            const Rotation& g = rotations[q];
            const double a = z[g.k], c = z[g.j];
            z[g.k] = g.cs * a - g.sn * c, z[g.j] = g.sn * a + g.cs * c;
        }
        for (std::size_t q = reflections.size(); q-- > 0;) {
            const Reflection& h = reflections[q];
            const double* v = vectors.data() + h.begin;
            double s = z[h.j];
            for (std::size_t k = 0; k < h.count; ++k) s += v[k] * x[order[h.row + k]];
            s *= h.t;
            z[h.j] -= s;
            for (std::size_t k = 0; k < h.count; ++k) x[order[h.row + k]] -= v[k] * s;
        }
        return x;
    }
    SparseMatrix rows_with_pivot(Vector& c) const {                          // the staircase, and in c its right-hand side
        SparseMatrix S;
        S.cols = n;
        c.clear();
        for (std::size_t j = 0; j < n; ++j) {
            if (!pivot[j]) continue;
            for (std::size_t k = j; k < end[j]; ++k) S.col.push_back(k), S.val.push_back(row(j)[k - j]);
            S.row_ptr.push_back(S.col.size());
            c.push_back(rhs[j]);
        }
        S.rows = c.size();
        return S;
    }
};

inline void check_banded_qr(const SparseMatrix& A, const Vector& b, const char* message) {
    if (b.size() != A.rows) throw std::invalid_argument(message);
}

}  // namespace detail

inline BandedQrResult minimum_norm_banded(const SparseMatrix& A, const Vector& b, BandedQrOptions opt = {}) {
    detail::check_banded_qr(A, b, "absla::minimum_norm_banded: size of b != rows of A");
    const detail::BandedR R(detail::transpose(A), nullptr, opt.dep_tol, true);
    BandedQrResult res;
    res.rank = R.rank;
    res.x = R.times_q(R.solve_transposed(b), A.cols);
    const double size = norm(res.x);
    for (std::size_t i = 0; i < A.rows; ++i) {
        const double r = A.row_dot(i, res.x.data()) - b[i];
        res.residual_norm = std::hypot(res.residual_norm, r);
        res.compatible = res.compatible && detail::equation_holds(r, b[i], A.row_norm(i), size, opt.res_tol);
    }
    return res;
}

inline BandedQrResult least_squares_banded(const SparseMatrix& A, const Vector& b, BandedQrOptions opt = {}) {
    detail::check_banded_qr(A, b, "absla::least_squares_banded: size of b != rows of A");
    const detail::BandedR R(A, &b, opt.dep_tol, false);
    BandedQrResult res;
    res.rank = R.rank;
    res.residual_norm = R.left;
    if (R.rank == A.cols) {
        res.x = R.solve(R.rhs);
    } else {
        // The rows left are independent and have the solutions of the least squares problem: the shortest one is wanted.
        Vector c;
        const SparseMatrix S = R.rows_with_pivot(c);
        res.x = minimum_norm_banded(S, c, {0.0, opt.res_tol}).x;
    }
    return res;
}

}  // namespace absla

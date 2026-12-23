// interlocking.hpp - the generalized ABS algorithm and the WZ, ZW and octant factorizations.
//
// SOURCE
//   [GRM21] Golpar-Raboky, Mahdavi-Amiri, A generalization of the ABS algorithms and its application
//   to some special real and integer matrix factorizations, Iranian J. Numer. Anal. Optim. 12
//   (2022) 301-314.
//
// THE IDEA
//   The basic ABS method takes the rows of A one at a time, from the first to the last, and gives
//   A P = L with L lower triangular.  Here the rows are taken in ANY order and in blocks; the zeros
//   of C = A P follow that order, so C can have other shapes.  Block k is described by three lists:
//     rows[k]       rows of A eliminated at step k
//     pivots[k]     rows of the Abaffian used as search directions (F_k = Q_k = these unit vectors)
//     placement[k]  columns of P where these directions are written
//   Step k, starting from H = I:
//     S = H A(rows,:)^T,   P(:, placement) = H(pivots,:)^T,   H = H - S (S(pivots,:))^-1 H(pivots,:)
//   The method exists if each pivot block S(pivots,:) is nonsingular.  There is no pivoting for
//   stability: with doubles, use it on matrices for which the shape itself is wanted.
//
// SHAPES (n = 5; x = possible nonzero)
//        W           Z           S           O
//    x . . . x   x x x x x   x x x x x   . . x . .
//    x x . x x   . x x x .   x x . x x   . x x x .
//    x x x x x   . . x . .   x . . . x   x x x x x
//    x x . x x   . x x x .   x x . x x   . x x x .
//    x . . . x   x x x x x   x x x x x   . . x . .
//
// WHAT WE FOUND WHILE CHECKING THE PAPER (details in docs/INTEGER_ABS.md)
//   * The text, the MATLAB code (Figure 2) and Example 2 use different pivots and placements.  Having
//     both lists as arguments covers all of them.
//   * The octant form of Example 2 is the ZW factorization with the columns of P and C permuted.
//   * Integer case: Remark 1 asks that the diagonal blocks A(rows_k, pivots_k) be unimodular.  This is
//     not sufficient (3 x 3 counterexample in the tests).  The right condition is the one of Remarks
//     2-4, on the NESTED submatrices, that is on the pivot blocks computed here; and the last block
//     does not matter, because its inverse is never used.
#pragma once
#include <cstddef>
#include <stdexcept>
#include <utility>
#include <vector>

#include "bigint.hpp"
#include "diophantine.hpp"
#include "matrix.hpp"

namespace absla {

using IndexBlocks = std::vector<std::vector<std::size_t>>;

// {0, n-1}, {1, n-2}, ... : from the borders to the centre.  If n is odd the last block is the centre.
inline IndexBlocks blocks_outside_in(std::size_t n) {
    IndexBlocks blocks;
    for (std::size_t k = 0; 2 * k < n; ++k) {
        if (k == n - 1 - k) blocks.push_back({k});
        else blocks.push_back({k, n - 1 - k});
    }
    return blocks;
}
// The same blocks from the centre to the borders.
inline IndexBlocks blocks_inside_out(std::size_t n) {
    const IndexBlocks b = blocks_outside_in(n);
    return IndexBlocks(b.rbegin(), b.rend());
}

// A P = C.  MatrixType is Matrix (doubles) or IntegerMatrix (exact).
template <class MatrixType>
struct GeneralizedAbsResult {
    MatrixType P, C;
    bool completed = true;         // false: the pivot block `failed_block` cannot be inverted
    std::size_t failed_block = 0;  // (doubles: singular; integers: determinant different from +-1)
};
template <class MatrixType>
using GeneralizedABSResult [[deprecated("renamed GeneralizedAbsResult")]] = GeneralizedAbsResult<MatrixType>;   // name until 2.0.0

namespace detail {

// Inverse of a pivot block; false if it does not exist.  Gauss-Jordan with partial pivoting.
inline bool invert_block(Matrix M, Matrix& inverse) {
    const std::size_t n = M.rows;
    inverse = Matrix::identity(n);
    for (std::size_t k = 0; k < n; ++k) {
        std::size_t p = k;
        for (std::size_t i = k + 1; i < n; ++i)
            if (std::fabs(M(i, k)) > std::fabs(M(p, k))) p = i;
        if (M(p, k) == 0) return false;
        const double pivot = M(p, k);
        for (std::size_t j = 0; j < n; ++j) {
            std::swap(M(p, j), M(k, j));
            std::swap(inverse(p, j), inverse(k, j));
            M(k, j) /= pivot;
            inverse(k, j) /= pivot;
        }
        for (std::size_t i = 0; i < n; ++i) {
            const double f = M(i, k);
            if (i == k || f == 0) continue;
            for (std::size_t j = 0; j < n; ++j) {
                M(i, j) -= f * M(k, j);
                inverse(i, j) -= f * inverse(k, j);
            }
        }
    }
    return true;
}
// The inverse of an integer matrix is an integer matrix only if the determinant is +-1; its Hermite
// form is then the identity, M U = I, so U is the inverse.
inline bool invert_block(const IntegerMatrix& M, IntegerMatrix& inverse) {
    HermiteForm f = hermite_normal_form(M);
    if (!(f.L == IntegerMatrix::identity(M.rows))) return false;
    inverse = std::move(f.U);
    return true;
}

}  // namespace detail

template <class MatrixType>
GeneralizedAbsResult<MatrixType> generalized_abs(const MatrixType& A, const IndexBlocks& rows,
                                                 const IndexBlocks& pivots, const IndexBlocks& placement) {
    const std::size_t n = A.rows;
    // Each family of blocks must contain every index exactly once, with the same block sizes.
    if (A.cols != n || rows.size() != pivots.size() || rows.size() != placement.size())
        throw std::invalid_argument("generalized_abs: square matrix and equal numbers of blocks needed");
    for (const IndexBlocks* family : {&rows, &pivots, &placement}) {
        std::vector<bool> seen(n, false);
        std::size_t count = 0;
        for (std::size_t k = 0; k < rows.size(); ++k) {
            if ((*family)[k].size() != rows[k].size())
                throw std::invalid_argument("generalized_abs: blocks of different size");
            for (std::size_t i : (*family)[k]) {
                if (i >= n || seen[i]) throw std::invalid_argument("generalized_abs: not a partition of the indices");
                seen[i] = true;
                ++count;
            }
        }
        if (count != n) throw std::invalid_argument("generalized_abs: not a partition of the indices");
    }

    GeneralizedAbsResult<MatrixType> r;
    r.P = MatrixType(n, n);
    r.C = MatrixType(n, n);
    MatrixType H = MatrixType::identity(n);
    for (std::size_t k = 0; k < rows.size(); ++k) {
        const std::size_t q = rows[k].size();
        for (std::size_t c = 0; c < q; ++c)
            for (std::size_t j = 0; j < n; ++j) r.P(j, placement[k][c]) = H(pivots[k][c], j);
        if (k + 1 == rows.size()) break;  // the last update would only turn H into zero

        MatrixType S(n, q), M(q, q), inverse;
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t c = 0; c < q; ++c)
                for (std::size_t j = 0; j < n; ++j) S(i, c) += H(i, j) * A(rows[k][c], j);
        for (std::size_t i = 0; i < q; ++i)
            for (std::size_t c = 0; c < q; ++c) M(i, c) = S(pivots[k][i], c);
        if (!detail::invert_block(M, inverse)) {
            r.completed = false;
            r.failed_block = k;
            return r;
        }
        // G = M^-1 H(pivots,:), computed before H changes; then H = H - S G.
        MatrixType G(q, n);
        for (std::size_t i = 0; i < q; ++i)
            for (std::size_t c = 0; c < q; ++c)
                for (std::size_t j = 0; j < n; ++j) G(i, j) += inverse(i, c) * H(pivots[k][c], j);
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t c = 0; c < q; ++c)
                for (std::size_t j = 0; j < n; ++j) H(i, j) -= S(i, c) * G(c, j);
    }
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j)
            for (std::size_t l = 0; l < n; ++l) r.C(i, j) += A(i, l) * r.P(l, j);
    return r;
}

// C is a W-matrix and P a Z-matrix.
template <class MatrixType>
GeneralizedAbsResult<MatrixType> wz_factorization(const MatrixType& A) {
    const IndexBlocks b = blocks_outside_in(A.rows);
    return generalized_abs(A, b, b, b);
}
// C is a Z-matrix and P a W-matrix.
template <class MatrixType>
GeneralizedAbsResult<MatrixType> zw_factorization(const MatrixType& A) {
    const IndexBlocks b = blocks_inside_out(A.rows);
    return generalized_abs(A, b, b, b);
}
// C is an S-matrix and P an O-matrix: Example 2 of [GRM21].  Even order only (with an odd order the
// blocks taken from the centre and from the borders have different sizes).
template <class MatrixType>
GeneralizedAbsResult<MatrixType> octant_factorization(const MatrixType& A) {
    if (A.rows % 2) throw std::invalid_argument("octant_factorization: the order must be even");
    const IndexBlocks centre = blocks_inside_out(A.rows);
    return generalized_abs(A, centre, centre, blocks_outside_in(A.rows));
}

}  // namespace absla

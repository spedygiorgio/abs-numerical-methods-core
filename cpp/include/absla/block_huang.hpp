// block_huang.hpp - BLOCK MODIFIED HUANG algorithm (the "MHUANGBLOCK" code of Bodon 1993).
//
// =============================================================================================
// WHAT IT IS
// =============================================================================================
// The Huang algorithm is the basic-class ABS method with H_1 = I, z_i = w_i = a_i.  Its Abaffian
// stays a symmetric ORTHOGONAL PROJECTOR,  H_i = I - Q_i Q_i^T,  where the columns of Q_i are an
// orthonormal basis of the rows already processed; p_i = H_i a_i is Gram-Schmidt on the rows of A
// and, from x_1 = 0, the iterates are the solutions of MINIMUM Euclidean norm of the first i
// equations.  The MODIFIED Huang algorithm applies the projector twice, p_i = H_i (H_i a_i), which
// is the same in exact arithmetic and much more accurate in floating point (Broyden 1985 / 1991:
// the i-1 eigenvalues of H_i that should be zero grow two orders less).
//
// The BLOCK form (Abaffy-Spedicato 1989, "block ABS") processes k equations A_B x = b_B at once:
//        H_{B+1} = H_B - H_B A_B^T (A_B H_B A_B^T)^{-1} A_B H_B
//        x_{B+1} = x_B - H_B A_B^T (A_B H_B A_B^T)^{-1} (A_B x_B - b_B).
// For Huang this is the same projector, written for k rows.  In exact arithmetic the block and
// the row-by-row algorithm produce the same x and the same H; only the ORDER of the arithmetic
// changes.  Spedicato-Xia (NATO ASI 434, 1994, sec. 4.7) report Bodon's measurements (Report
// DMSIA 9/93, Alliant FX/80, single precision, random integer matrix and solution):
//
//        n    ALGORITHM     ER1    ER2    SEC    MFLOP
//       100   LAPACK        3E-5   1E-6   0.201   3.39
//             MHUANG        7E-7   2E-7   0.240  21.08
//             MHUANGBLOCK   4E-6   2E-7   0.155  19.69
//       500   LAPACK        1E-4   8E-6   6.233  13.43
//             MHUANG        2E-5   4E-7  14.26   35.06
//             MHUANGBLOCK   1E-5   3E-7   4.19   66.41
//
// (ER1 = relative error of x, ER2 = residual / ||b||).  examples/benchmark_bodon93.cpp repeats
// that experiment on a modern machine.
//
// =============================================================================================
// HOW IT IS COMPUTED HERE (factored form of the Abaffian)
// =============================================================================================
// We never form the n x n matrix H.  We keep Q (one orthonormal vector per independent row) and
// apply H y = y - Q (Q^T y).  For a block of k rows (the vectors y_1..y_k = a_j):
//   1. projection against the OLD rows, for the whole block at once ("matrix-matrix"):
//          G = Q^T Y,   Y <- Y - Q G           (done twice for the modified algorithm)
//      Every vector of Q is read from memory once per BLOCK instead of once per ROW: this is
//      where the speed comes from, as in LAPACK's blocked LU (and as in blocked_lx.hpp).
//   2. inside the block, row by row: project y_j against the vectors created earlier in the
//      same block (again twice), test for dependence, normalise q = y_j / ||y_j||, and move
//          x <- x + q (b_j - a_j^T x) / (a_j^T q)              (the Huang step, alpha_j = r_j / a_j^T p_j)
//      which satisfies equation j while keeping the previous ones (q is orthogonal to them).
//
// WHY THE BLOCK NEEDS ONE MORE REPROJECTION.  After point 1 the vectors y_j are orthogonal to the old
// Q up to errors of size eps ||y_j||.  Point 2 can shorten y_j a lot, when row j is nearly a combination
// of the old rows AND of the previous rows of its own block; the errors along the old Q keep their size, so
// after the normalisation they are eps ||y_j|| / ||y_j new||, much larger than eps (with cond = 1e10 and
// block 64 the error on x was 100 times that of block 1).
// Reprojecting inside the block does not see them.  Hence, when the length drops below one half, y_j is
// projected again on the WHOLE basis (the "twice is enough" criterion of Gram-Schmidt).  With
// block = 1 nothing happens in point 2 and the case does not arise.  The rows that do not need it cost
// nothing more.
//
// block = 1 gives the ordinary (row-by-row) modified Huang algorithm in factored form.
//
// Cost (n x n system, full rank): about 2 n^3 multiplications for the modified algorithm (two
// projections, each 2 n i for row i), n^3 for the plain Huang (passes = 1).  The dense-H version
// of classic.hpp costs about 3 n^3 (s = H a, p = H s, rank-one update of H).
//
// DEPENDENT / INCOMPATIBLE ROWS.  If ||H a_j|| <= dep_tol ||a_j|| the row is a combination of the
// previous ones: it is skipped if its residual is (relatively) zero, otherwise the system has no
// solution and we stop, exactly as in classic.hpp.
//
// PRECISION.  The template parameter T is the arithmetic type (double, or float to repeat the
// single-precision experiment of Bodon).  The input is always the library's double Matrix.
// =============================================================================================
#pragma once
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <vector>

#include "matrix.hpp"

namespace absla {

struct BlockHuangOptions {
    std::size_t block = 64;   // rows per block; 1 = row-by-row (unblocked) algorithm
    int passes = 2;           // 1 = Huang, 2 = MODIFIED Huang (reprojection), 3 = one more
    double dep_tol = -1.0;    // dependence test ||H a|| <= dep_tol ||a||; negative = automatic,
                              // 10 eps sqrt(max(m,n)) with eps of the arithmetic type T (as auto_tol)
    double res_tol = -1.0;    // compatibility test for dependent rows; negative = automatic,
                              // max(1e-8, 1000 eps sqrt(max(m,n)))
};

template <class T>
struct BlockHuangResultT {
    std::vector<T> x;                          // minimum-norm solution (if compatible)
    std::size_t rank = 0;                      // number of independent rows
    std::vector<std::size_t> dependent_rows;   // rows skipped as dependent and compatible
    bool compatible = true;
    std::size_t failed_row = 0;                // first incompatible row (if !compatible)
    std::vector<std::vector<T>> Q;             // orthonormal basis of the row space of A
};
using BlockHuangResult = BlockHuangResultT<double>;

template <class T = double>
BlockHuangResultT<T> solve_block_huang(const Matrix& A, const Vector& b, BlockHuangOptions opt = {}) {
    const std::size_t m = A.rows, n = A.cols;
    if (b.size() != m) throw std::invalid_argument("absla::solve_block_huang: size of b != rows of A");
    if (opt.passes < 1) throw std::invalid_argument("absla::solve_block_huang: passes must be >= 1");
    const std::size_t kb = std::max<std::size_t>(opt.block, 1);
    const T eps = std::numeric_limits<T>::epsilon();
    const T size = std::sqrt(T(std::max(m, n)));
    const T dep_tol = opt.dep_tol >= 0 ? T(opt.dep_tol) : T(10) * eps * size;
    const T res_tol = opt.res_tol >= 0 ? T(opt.res_tol) : std::max(T(1e-8), T(1000) * eps * size);

    auto dotT = [n](const T* a, const T* c) { T s = 0; for (std::size_t k = 0; k < n; ++k) s += a[k] * c[k]; return s; };
    // As absla::norm: when the squares overflow or vanish the sum is repeated on scaled numbers.
    auto normT = [n, eps](const T* a) {
        T s = 0, big = 0, scaled = 0;
        for (std::size_t k = 0; k < n; ++k) s += a[k] * a[k];
        if (s > std::numeric_limits<T>::min() / (eps * eps) && s < std::numeric_limits<T>::max()) return std::sqrt(s);
        for (std::size_t k = 0; k < n; ++k) big = std::max(big, std::fabs(a[k]));
        if (big == T(0) || !std::isfinite(big)) return big;
        for (std::size_t k = 0; k < n; ++k) scaled += (a[k] / big) * (a[k] / big);
        return big * std::sqrt(scaled);
    };

    BlockHuangResultT<T> res;
    res.x.assign(n, T(0));
    std::vector<std::vector<T>>& Q = res.Q;
    Q.reserve(std::min(m, n));

    // The block is stored TRANSPOSED, Yt[c * kb + j] = component c of row j, so that both
    // block operations below have an inner loop over the k rows of the block (contiguous, no
    // reduction): the compiler vectorises them, as in a matrix-matrix product.
    std::vector<T> Yt(n * kb);
    std::vector<std::vector<T>> arow(kb, std::vector<T>(n));  // the rows of the block in type T
    std::vector<T> G;                                         // G = Q^T Y  (rank x block)
    std::vector<T> y(n);                                      // one row being finished

    for (std::size_t first = 0; first < m; first += kb) {
        const std::size_t k = std::min(kb, m - first);
        for (std::size_t j = 0; j < k; ++j)
            for (std::size_t c = 0; c < n; ++c) Yt[c * kb + j] = arow[j][c] = T(A(first + j, c));

        // ---- 1. project the whole block against the OLD basis Q: Y <- Y - Q (Q^T Y), `passes` times
        const std::size_t r0 = Q.size();
        if (r0 > 0 && r0 < n) {
            G.assign(r0 * kb, T(0));
            for (int pass = 0; pass < opt.passes; ++pass) {
                // G(t, :) = q_t^T Y  -- q_t is read once for the k rows of the block.
                // Different t are independent: with OpenMP they run on different threads.
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if (r0 * n * k > 2000000)
#endif
                for (std::ptrdiff_t tt = 0; tt < static_cast<std::ptrdiff_t>(r0); ++tt) {
                    const std::size_t t = static_cast<std::size_t>(tt);
                    const T* q = Q[t].data();
                    T* g = &G[t * kb];
                    if (k == 1) {               // a single row: a plain dot product (stride kb)
                        T acc = 0;
                        for (std::size_t c = 0; c < n; ++c) acc += q[c] * Yt[c * kb];
                        g[0] = acc;
                        continue;
                    }
                    std::fill(g, g + k, T(0));
                    for (std::size_t c = 0; c < n; ++c) {
                        const T qc = q[c];
                        const T* yc = &Yt[c * kb];
                        for (std::size_t j = 0; j < k; ++j) g[j] += qc * yc[j];
                    }
                }
                // Y -= Q G :  y_j loses sum_t G(t, j) q_t.  The components c are split in chunks
                // of `chunk`: a chunk of Yt stays in cache while all the q_t are subtracted from
                // it, and different chunks are independent (one per thread with OpenMP).
                const std::size_t chunk = 128;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if (r0 * n * k > 2000000)
#endif
                for (std::ptrdiff_t cc = 0; cc < static_cast<std::ptrdiff_t>((n + chunk - 1) / chunk); ++cc) {
                    const std::size_t c0 = static_cast<std::size_t>(cc) * chunk, c1 = std::min(n, c0 + chunk);
                    for (std::size_t t = 0; t < r0; ++t) {
                        const T* q = Q[t].data();
                        const T* g = &G[t * kb];
                        if (k == 1) {
                            const T g0 = g[0];
                            for (std::size_t c = c0; c < c1; ++c) Yt[c * kb] -= g0 * q[c];
                            continue;
                        }
                        for (std::size_t c = c0; c < c1; ++c) {
                            const T qc = q[c];
                            T* yc = &Yt[c * kb];
                            for (std::size_t j = 0; j < k; ++j) yc[j] -= qc * g[j];
                        }
                    }
                }
            }
        }

        // ---- 2. inside the block, row by row ---------------------------------------------------
        for (std::size_t j = 0; j < k; ++j) {
            const std::size_t row = first + j;
            for (std::size_t c = 0; c < n; ++c) y[c] = Yt[c * kb + j];
            const T* a = arow[j].data();
            const T na = normT(a);
            // y <- y - sum_t q_t (q_t^T y), t = from, from+1, ... (modified Gram-Schmidt)
            auto project = [&](std::size_t from) {
                for (std::size_t t = from; t < Q.size(); ++t) {
                    const T g = dotT(Q[t].data(), y.data());
                    const T* q = Q[t].data();
                    for (std::size_t c = 0; c < n; ++c) y[c] -= g * q[c];
                }
            };
            T before = normT(y.data());
            // project against the vectors created earlier in THIS block
            for (int pass = 0; pass < opt.passes; ++pass) project(r0);
            T ny = normT(y.data());
            // Modified Huang: if y became much shorter, its rounding errors became relatively larger,
            // also along the vectors of the PREVIOUS blocks.  Reproject on the whole basis until the
            // length settles (see "WHY THE BLOCK NEEDS ONE MORE REPROJECTION" above).
            for (int again = 0; opt.passes > 1 && again < 3 && ny < T(0.5) * before && ny > dep_tol * na; ++again) {
                before = ny;
                project(0);
                ny = normT(y.data());
            }
            const T ri = dotT(a, res.x.data()) - T(b[row]);         // violation of equation `row`

            if (Q.size() == n || ny <= dep_tol * std::max(na, std::numeric_limits<T>::min())) {
                const T scale = std::fabs(T(b[row])) + na * normT(res.x.data());
                if (std::fabs(ri) <= res_tol * std::max(scale, std::numeric_limits<T>::min())) {
                    res.dependent_rows.push_back(row);               // redundant and compatible
                    continue;
                }
                res.compatible = false;                              // dependent but violated
                res.failed_row = row;
                return res;
            }
            // new orthonormal direction q = H a / ||H a||, and the Huang step along it
            std::vector<T> q(y);
            for (T& v : q) v /= ny;
            const T alpha = ri / dotT(a, q.data());                  // a^T q = ||H a|| in theory
            for (std::size_t c = 0; c < n; ++c) res.x[c] -= alpha * q[c];
            Q.push_back(std::move(q));
        }
    }
    res.rank = Q.size();
    return res;
}

}  // namespace absla

// benchmark_banded_qr.cpp - least squares and minimum norm solutions with band matrices: banded_qr.hpp against the band Cholesky
// factorisation of the normal equations (LAPACK), SuiteSparseQR, and the ABS methods as they are.  One thread: set
// OPENBLAS_NUM_THREADS=1.
//
// The matrix is a staircase: row i has w consecutive random elements in [-1, 1], from column  i (n - w) / (m - 1)  (rounded).
//   orthogonal     least_squares_banded, minimum_norm_banded
//   normal eq.     A^T A (or A A^T) and dpbsv: the fastest.  It fails from cond(A) = 1e8, and for least squares its
//                  error is proportional to cond(A)^2
//   SPQR           SuiteSparseQR, the faster of its default ordering and of the natural one; Q is applied to b and not kept for least squares, kept for minimum norm
//   Huang          minimum norm only: the ABS algorithm of Huang, with the part of H that later equations touch
// Second table: the same with A made ill-conditioned, cond(A) about 10 / delta: each odd row is almost equal to the row before, difference `delta`; m = n / 2.
// (Least squares: the transposed.)
// The first table has the best time of 3 runs, in ms; the error is that of x, relative, the largest component.
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdio>
#include <random>
#include <string>
#include <vector>

#include "absla/banded_qr.hpp"
#ifdef HAVE_LAPACKE
#include <lapacke.h>
#endif
#ifdef HAVE_SPQR
#include <SuiteSparseQR.hpp>
#endif
using namespace absla;

template <class F>
static double milliseconds(F&& f) {
    const auto t0 = std::chrono::steady_clock::now();
    f();
    return 1e3 * std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
}
static double error(const Vector& x, const Vector& exact) {
    double e = 0, size = 0;
    for (std::size_t j = 0; j < x.size(); ++j) e = std::max(e, std::fabs(x[j] - exact[j])), size = std::max(size, std::fabs(exact[j]));
    return std::isfinite(norm(x)) ? e / size : INFINITY;
}

#ifdef HAVE_LAPACKE
// N = T T^T for the rows of T, in band storage, and N y = c with dpbsv.
static Vector normal_equations(const SparseMatrix& T, Vector c) {
    const std::size_t n = T.rows;
    const SparseMatrix S = detail::transpose(T);
    std::size_t band = 0;
    for (std::size_t j = 0; j < S.rows; ++j)
        if (S.row_ptr[j] < S.row_ptr[j + 1]) band = std::max(band, S.col[S.row_ptr[j + 1] - 1] - S.col[S.row_ptr[j]]);
    Vector ab((band + 1) * n, 0.0);
    for (std::size_t j = 0; j < S.rows; ++j)
        for (std::size_t p = S.row_ptr[j]; p < S.row_ptr[j + 1]; ++p)
            for (std::size_t q = p; q < S.row_ptr[j + 1]; ++q) ab[S.col[p] * (band + 1) + (S.col[q] - S.col[p])] += S.val[p] * S.val[q];
    if (LAPACKE_dpbsv_work(LAPACK_COL_MAJOR, 'L', (lapack_int)n, (lapack_int)band, 1, ab.data(), (lapack_int)band + 1, c.data(), (lapack_int)n) != 0)
        c.assign(n, NAN);
    return c;
}
#endif

#ifdef HAVE_SPQR
// The matrix is given by its transposed T: SuiteSparse wants the columns.
static Vector spqr(const SparseMatrix& T, Vector b, int ordering, bool minimum_norm) {
    cholmod_common cc;
    cholmod_l_start(&cc);
    std::vector<SuiteSparse_long> start(T.row_ptr.begin(), T.row_ptr.end()), index(T.col.begin(), T.col.end());
    cholmod_sparse S{};
    S.nrow = T.cols, S.ncol = T.rows, S.nzmax = T.nnz(), S.p = start.data(), S.i = index.data(), S.x = const_cast<double*>(T.val.data());
    S.itype = CHOLMOD_LONG, S.xtype = CHOLMOD_REAL, S.dtype = CHOLMOD_DOUBLE, S.sorted = 1, S.packed = 1;
    cholmod_dense B{};
    B.nrow = T.cols, B.ncol = 1, B.nzmax = T.cols, B.d = T.cols, B.x = b.data(), B.xtype = CHOLMOD_REAL, B.dtype = CHOLMOD_DOUBLE;
    cholmod_dense* X = minimum_norm ? SuiteSparseQR_min2norm<double>(ordering, SPQR_DEFAULT_TOL, &S, &B, &cc)
                                    : SuiteSparseQR<double>(ordering, SPQR_DEFAULT_TOL, &S, &B, &cc);
    Vector x(T.rows, NAN);
    if (X) std::copy_n(static_cast<double*>(X->x), T.rows, x.begin());
    cholmod_l_free_dense(&X, &cc);
    cholmod_l_finish(&cc);
    return x;
}
#endif

// The algorithm of Huang: s = H a, H <- H - s s^T / (a^T s).  Only the block of H on the columns seen by the equation is kept: the old
// columns are forgotten, the new ones enter as rows of the identity.  In exact arithmetic
//     p_i = a_i - sum_k (a_i^T p_k / d_k) p_k ,   d_k = a_k^T p_k ,    so  A = L P^T,   L D L^T y = b,   x = A^T y,
// where a_i^T p_k needs of p_k only the part in the window.
static Vector huang_window(const SparseMatrix& A, const Vector& b) {
    const std::size_t m = A.rows;
    std::vector<std::size_t> first(m), last(m), begin(m + 1, 0);
    for (std::size_t i = 0; i < m; ++i) {
        first[i] = A.col[A.row_ptr[i]], last[i] = std::max(i ? last[i - 1] : 0, A.col[A.row_ptr[i + 1] - 1] + 1);
        begin[i + 1] = begin[i] + (last[i] - first[i]);
    }
    std::size_t width = 1;
    for (std::size_t i = 0; i < m; ++i) width = std::max(width, last[i] - first[i]);
    Matrix H(width, width);                                       // element (j, k) at (j mod width, k mod width)
    Vector p(begin[m]), d(m), z = b, y(m);
    struct Coefficient { std::size_t i, k; double value; };
    std::vector<Coefficient> L;
    std::size_t reached = 0;
    for (std::size_t i = 0; i < m; ++i) {
        for (; reached < last[i]; ++reached) {
            const std::size_t j = reached % width;
            for (std::size_t k = 0; k < width; ++k) H(j, k) = H(k, j) = 0;
            H(j, j) = 1;
        }
        double* s = p.data() + begin[i];
        const std::size_t f = first[i], size = last[i] - f;
        for (std::size_t j = 0; j < size; ++j) {
            s[j] = 0;
            for (std::size_t q = A.row_ptr[i]; q < A.row_ptr[i + 1]; ++q) s[j] += H((f + j) % width, A.col[q] % width) * A.val[q];
        }
        d[i] = 0;
        for (std::size_t q = A.row_ptr[i]; q < A.row_ptr[i + 1]; ++q) d[i] += s[A.col[q] - f] * A.val[q];
        for (std::size_t j = 0; j < size; ++j) {
            const double t = s[j] / d[i];
            for (std::size_t k = 0; k < size; ++k) H((f + j) % width, (f + k) % width) -= t * s[k];
        }
        for (std::size_t k = i; k-- > 0 && last[k] > f;) {
            double t = 0;
            for (std::size_t q = A.row_ptr[i]; q < A.row_ptr[i + 1]; ++q)
                if (A.col[q] < last[k]) t += A.val[q] * p[begin[k] + (A.col[q] - first[k])];
            L.push_back({i, k, t / d[k]});
            z[i] -= L.back().value * z[k];
        }
    }
    for (std::size_t i = 0; i < m; ++i) y[i] = z[i] / d[i];
    for (std::size_t q = L.size(); q-- > 0;) y[L[q].k] -= L[q].value * y[L[q].i];
    return matTvec(A, y);
}

static SparseMatrix staircase(std::size_t m, std::size_t n, std::size_t w, double delta, std::mt19937& g) {
    std::uniform_real_distribution<double> d(-1, 1);
    std::vector<std::tuple<std::size_t, std::size_t, double>> t;
    t.reserve(m * w);
    Vector row(w);
    for (std::size_t i = 0; i < m; ++i) {
        const bool twin = delta > 0 && i % 2 == 1;
        const std::size_t first = std::size_t(double(twin ? i - 1 : i) * double(n - w) / double(m - 1));
        for (std::size_t q = 0; q < w; ++q) {
            row[q] = twin ? row[q] + delta * d(g) : d(g);
            t.emplace_back(i, first + q, row[q]);
        }
    }
    return SparseMatrix::from_triplets(m, n, std::move(t));
}

struct Cell {
    double ms = INFINITY, err = 0;
    bool used = false;
    void add(double time, double e) { ms = std::min(ms, time), err = std::max(err, e), used = true; }
    void print(bool time) const {
        if (!used) std::printf("  %9s %8s", "-", "-");
        else if (!std::isfinite(err)) std::printf("  %9s %8s", "fails", "-");
        else if (time) std::printf("  %9.1f %8.1e", ms, err);
        else std::printf("  %9s %8.1e", "", err);
    }
};

// One line of a table: the wide matrix A has m <= n rows.  Least squares are solved with A^T.
static void line(bool least_squares, std::size_t m, std::size_t n, std::size_t w, double delta) {
    Cell cell[4];
    for (unsigned run = 0; run < 3; ++run) {
        std::mt19937 g(run + 1);
        std::uniform_real_distribution<double> d(-1, 1);
        const SparseMatrix A = staircase(m, n, w, delta, g), T = detail::transpose(A);
        Vector y(m), x;
        for (double& t : y) t = d(g);
        double ms;
        if (least_squares) {                                       // T y = b + something orthogonal to the columns of T
            Vector b = matvec(T, y), r(n);
            for (double& t : r) t = d(g);
            const Vector q = minimum_norm_banded(A, matvec(A, r)).x;
            for (std::size_t j = 0; j < n; ++j) b[j] += 1e-3 * (r[j] - q[j]);
            ms = milliseconds([&] { x = least_squares_banded(T, b).x; });
            cell[0].add(ms, error(x, y));
#ifdef HAVE_LAPACKE
            ms = milliseconds([&] { x = normal_equations(A, matvec(A, b)); });
            cell[1].add(ms, error(x, y));
#endif
#ifdef HAVE_SPQR
            for (int ordering : {SPQR_ORDERING_DEFAULT, SPQR_ORDERING_FIXED}) {
                ms = milliseconds([&] { x = spqr(A, b, ordering, false); });
                cell[2].add(ms, error(x, y));
            }
#endif
        } else {
            const Vector exact = matvec(T, y), b = matvec(A, exact);   // in the space of the rows
            ms = milliseconds([&] { x = minimum_norm_banded(A, b).x; });
            cell[0].add(ms, error(x, exact));
#ifdef HAVE_LAPACKE
            ms = milliseconds([&] { x = matTvec(A, normal_equations(A, b)); });
            cell[1].add(ms, error(x, exact));
#endif
#ifdef HAVE_SPQR
            for (int ordering : {SPQR_ORDERING_DEFAULT, SPQR_ORDERING_FIXED}) {
                ms = milliseconds([&] { x = spqr(T, b, ordering, true); });
                cell[2].add(ms, error(x, exact));
            }
#endif
            ms = milliseconds([&] { x = huang_window(A, b); });
            cell[3].add(ms, error(x, exact));
        }
    }
    std::printf("%-13s %7zu %7zu %3zu %7.0e", least_squares ? "least squares" : "minimum norm", least_squares ? n : m, least_squares ? m : n, w, delta);
    for (const Cell& c : cell) c.print(delta == 0);
    std::printf("\n");
}

int main() {
    std::setvbuf(stdout, nullptr, _IOLBF, 1024);
    std::printf("%-13s %7s %7s %3s %7s  %9s %8s  %9s %8s  %9s %8s  %9s %8s\n", "problem", "rows", "columns", "w", "delta", "orthogonal", "error",
                "normal eq.", "error", "SPQR", "error", "Huang", "error");
    for (const bool ls : {true, false})
        for (auto [m, n, w] : {std::array<std::size_t, 3>{50000, 100000, 4}, {10000, 100000, 4}, {50000, 100000, 10}, {10000, 20000, 40}})
            line(ls, m, n, ls && n == 10 * m ? 4 : w, 0);
    for (const bool ls : {true, false})
        for (double delta : {1e-2, 1e-4, 1e-6, 1e-8}) line(ls, 5000, 10000, 10, delta);
}

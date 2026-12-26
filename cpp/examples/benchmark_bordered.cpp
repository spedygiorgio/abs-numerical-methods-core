// benchmark_bordered.cpp - band matrices with a border, and matrices full below the diagonal: banded.hpp against LAPACK and
// KLU, one thread.  Set OPENBLAS_NUM_THREADS=1.
//
// Bordered band: kl = ku = k diagonals on each side, the last p rows and p columns full, random entries in [-1, 1].
//   ABS         solve_bordered
//   dgbsv+Schur the usual way: band LU of the band part B, Schur complement of order p, one solution for each full column
//   KLU         general sparse LU (SuiteSparse).  Only on "dominant": on the others a pivot taken in the full row fills the whole
//               matrix (25 million elements in L + U already for n = 8000).  UMFPACK avoids this, but the time of its analysis
//               grows with n^2: 3.7 seconds for n = 100000
//   dominant    kl+ku+1 added to the diagonal: B is well conditioned
//   general     nothing added: B is random, its condition grows with n
//   singular B  tridiagonal with a zero diagonal and an odd order, bordered: B is exactly singular, A is not
// Full below the diagonal with ku diagonals above.  ABS (solve_banded_rows) asks for the rows one at a time; dgesv has
// the whole matrix, and so has dgbtrf on the transposed matrix, which is a band with ku diagonals below: the best use of LAPACK.  "memory" is what the method needs, computed from the sizes, in MB.
// Time: the best of 3 runs with different matrices, with the time to build the storage of the competitors excluded.
// Error: median over them of the largest error of x divided by the largest |x_j|.
#include <array>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <random>
#include <string>

#include "absla/absla.hpp"
#ifdef HAVE_LAPACKE
#include <lapacke.h>
#endif
#ifdef HAVE_KLU
#include <klu.h>
#endif
using namespace absla;

template <class F>
static double milliseconds(F&& f) {
    const auto t0 = std::chrono::steady_clock::now();
    f();
    return 1e3 * std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
}
static double error(const Vector& x, const Vector& y) {
    double e = 0, s = 0;
    for (std::size_t i = 0; i < y.size(); ++i) {
        if (!std::isfinite(x[i])) return INFINITY;
        e = std::max(e, std::fabs(x[i] - y[i])), s = std::max(s, std::fabs(y[i]));
    }
    return e / s;
}
struct Measure {
    double best = INFINITY;
    Vector errors;
    void add(double ms, double e) { best = std::min(best, ms), errors.push_back(e); }
    void print() {
        if (errors.empty()) { std::printf("  %9s %9s", "-", "-"); return; }
        std::sort(errors.begin(), errors.end());
        const double e = errors[errors.size() / 2];
        if (std::isfinite(e)) std::printf("  %9.1f %9.1e", best, e);
        else std::printf("  %9s %9s", "fails", "-");
    }
};

#ifdef HAVE_LAPACKE
// [B E; C G] [y; z] = [f; g]:   (G - C B^-1 E) z = g - C B^-1 f,   y = B^-1 (f - E z).
static Vector schur(const BorderedBandMatrix& A, const Vector& b, double& ms) {
    const std::size_t n = A.band.rows, p = A.last_cols.cols, kl = A.band.kl, ku = A.band.ku, ld = 2 * kl + ku + 1;
    Vector ab(ld * n), X(n * (p + 1)), S(p * p), z(p);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = A.band.first(i); j < A.band.last(i); ++j) ab[j * ld + kl + ku + i - j] = A.band(i, j);
        X[i] = b[i];
        for (std::size_t e = 0; e < p; ++e) X[(e + 1) * n + i] = A.last_cols(i, e);
    }
    std::vector<lapack_int> piv(n), piv2(p);
    lapack_int info = 0;
    ms = milliseconds([&] {
        info = LAPACKE_dgbsv_work(LAPACK_COL_MAJOR, (lapack_int)n, (lapack_int)kl, (lapack_int)ku, (lapack_int)(p + 1), ab.data(),
                                  (lapack_int)ld, piv.data(), X.data(), (lapack_int)n);
        for (std::size_t t = 0; t < p; ++t) {
            z[t] = b[n + t] - dot(A.last_rows.row(t), X.data(), n);
            for (std::size_t e = 0; e < p; ++e) S[t + e * p] = A.last_rows(t, n + e) - dot(A.last_rows.row(t), X.data() + (e + 1) * n, n);
        }
        if (info == 0) info = LAPACKE_dgesv_work(LAPACK_COL_MAJOR, (lapack_int)p, 1, S.data(), (lapack_int)p, piv2.data(), z.data(), (lapack_int)p);
        for (std::size_t e = 0; e < p; ++e)
            for (std::size_t i = 0; i < n; ++i) X[i] -= z[e] * X[(e + 1) * n + i];
    });
    X.resize(n);
    X.insert(X.end(), z.begin(), z.end());
    if (info != 0) X[0] = NAN;                               // B is singular
    return X;
}
#endif

#ifdef HAVE_KLU
static Vector klu(const BorderedBandMatrix& A, const Vector& b, double& ms) {
    // The rows of A are given as the columns of A^T, and A^T is solved transposed.
    std::vector<SuiteSparse_long> start{0}, index;
    Vector value, x;
    const std::size_t n = A.band.rows, p = A.last_cols.cols;
    for (std::size_t i = 0; i < n + p; ++i) {
        const auto add = [&](std::size_t j, double t) { if (t != 0) index.push_back((SuiteSparse_long)j), value.push_back(t); };
        if (i < n) {
            for (std::size_t j = A.band.first(i); j < A.band.last(i); ++j) add(j, A.band(i, j));
            for (std::size_t e = 0; e < p; ++e) add(n + e, A.last_cols(i, e));
        } else {
            for (std::size_t j = 0; j < n + p; ++j) add(j, A.last_rows(i - n, j));
        }
        start.push_back((SuiteSparse_long)index.size());
    }
    const auto N = (SuiteSparse_long)(n + p);
    x = b;
    ms = milliseconds([&] {
        klu_l_common common;
        klu_l_defaults(&common);
        klu_l_symbolic* symbolic = klu_l_analyze(N, start.data(), index.data(), &common);
        klu_l_numeric* numeric = symbolic ? klu_l_factor(start.data(), index.data(), value.data(), symbolic, &common) : nullptr;
        if (!numeric || !klu_l_tsolve(symbolic, numeric, N, 1, x.data(), &common)) x.assign(x.size(), NAN);
        klu_l_free_numeric(&numeric, &common);
        klu_l_free_symbolic(&symbolic, &common);
    });
    return x;
}
#endif

static void bordered() {
    std::printf("Bordered band matrices (ms, relative error)\n%-11s %7s %3s %3s  %9s %9s  %9s %9s  %9s %9s\n", "matrix", "n", "k", "p", "ABS",
                "error", "gbsv+Sch.", "error", "KLU", "error");
    for (const std::string kind : {"dominant", "general", "singular B"})
        for (auto [n, k, p] : {std::array<std::size_t, 3>{100000, 1, 1}, {50000, 2, 2}, {50000, 2, 10}, {20000, 5, 2}, {20000, 5, 10},
                               {10000, 20, 5}}) {
            if (kind == "singular B" && k > 1) continue;
            Measure ours, usual, sparse;
            for (unsigned run = 0; run < 3; ++run) {
                std::mt19937 g(run + 1);
                std::uniform_real_distribution<double> d(-1, 1);
                BorderedBandMatrix A(n, n, k, k, p, p);
                const std::size_t nb = n - p;                // odd for n = 100000, p = 1
                for (std::size_t i = 0; i < nb; ++i) {
                    for (std::size_t j = A.band.first(i); j < A.band.last(i); ++j) A.band(i, j) = d(g);
                    if (kind == "dominant") A.band(i, i) += double(2 * k + 1);
                    if (kind == "singular B") {
                        A.band(i, i) = 0;
                        if (i > 0) A.band(i, i - 1) = 1;
                        if (i + 1 < nb) A.band(i, i + 1) = 1;
                    }
                }
                for (double& t : A.last_cols.data) t = d(g);
                for (double& t : A.last_rows.data) t = d(g);
                Vector x(n);
                for (double& t : x) t = d(g);
                const Vector b = matvec(A, x);
                BandedResult r;
                double ms = milliseconds([&] { r = solve_bordered(A, b); });
                ours.add(ms, r.rank == n ? error(r.x, x) : INFINITY);
#ifdef HAVE_LAPACKE
                { const Vector y = schur(A, b, ms); usual.add(ms, error(y, x)); }
#endif
#ifdef HAVE_KLU
                if (kind == "dominant") { const Vector y = klu(A, b, ms); sparse.add(ms, error(y, x)); }
#endif
            }
            std::printf("%-11s %7zu %3zu %3zu", kind.c_str(), n, k, p);
            ours.print(), usual.print(), sparse.print();
            std::printf("\n");
        }
}

// "integral": the boundary value problem  -u'' + int_0^t K(t,s) u(s) ds = f,  u(0) = u(1) = 0,  K = 10 cos(5 t s) exp(s - t), by second
// differences and the trapezoidal rule: ku = 1, and every row has the whole past.  An element costs a cosine and an exponential,
// for both methods: only the solution is timed for dgesv, solution AND elements for ABS, so there is also the time of the elements.
// "random": elements in [-1, 1] / sqrt(n) below the band, [-1, 1] in the band, 3 added to the diagonal.  (Without this scaling
// matrices of this form are so ill-conditioned that no method gives a correct digit.)
static void full_below() {
    std::printf("Full below the diagonal, ku diagonals above (ms, relative error, MB)\n%-9s %6s %3s  %9s  %9s %9s %8s  %9s %9s %8s  %9s %9s %8s\n", "matrix",
                "n", "ku", "elements", "ABS", "error", "memory", "dgesv", "error", "memory", "dgbtrf A^T", "error", "memory");
    for (auto [n, ku] : {std::array<std::size_t, 2>{1000, 0}, {4000, 0}, {1000, 1}, {4000, 1}, {4000, 5}, {4000, 20}}) {   // 0: integral
        const bool integral = ku == 0;
        const std::size_t above = integral ? 1 : ku, w = above + 1, size = n;
        Measure ours, lu, band, elements;
        for (unsigned run = 0; run < 3; ++run) {
            const auto row = [&](std::size_t i, double* a) {
                const std::size_t end = std::min(size, i + w);
                if (integral) {
                    const double h = 1.0 / double(size + 1), t = double(i + 1) * h;
                    for (std::size_t j = 0; j <= i; ++j) {
                        const double s = double(j + 1) * h;
                        a[j] = h * (j == i ? 0.5 : 1.0) * 10 * std::cos(5 * t * s) * std::exp(s - t);
                    }
                    a[i] += 2 / (h * h);
                    if (i > 0) a[i - 1] -= 1 / (h * h);
                    if (i + 1 < size) a[i + 1] = -1 / (h * h);
                } else {
                    // a cheap generator which starts again for each row: the rows are the same whenever they are asked for
                    std::uint64_t z = (i + 1) * 0x9E3779B97F4A7C15ull + run;
                    const double scale = 1 / std::sqrt(double(size));
                    for (std::size_t j = 0; j < end; ++j) {
                        z ^= z << 13, z ^= z >> 7, z ^= z << 17;
                        const double r = 2 * double(z >> 11) * 0x1p-53 - 1;
                        a[j] = j + ku >= i ? r : scale * r;
                    }
                    a[i] += 3;
                }
            };
            std::mt19937 g(run + 1);
            std::uniform_real_distribution<double> d(-1, 1);
            Vector x(n), a(n), b(n);
            for (double& t : x) t = d(g);
            elements.add(milliseconds([&] { for (std::size_t i = 0; i < size; ++i) row(i, a.data()), b[i] = a[size / 2]; }), 0);
            for (std::size_t i = 0; i < n; ++i) row(i, a.data()), b[i] = dot(a.data(), x.data(), std::min(n, i + w));
            BandedResult r;
            double ms = milliseconds([&] { r = solve_banded_rows({size, size, size, above, 0, 0}, row, b); });
            ours.add(ms, r.rank == n ? error(r.x, x) : INFINITY);
#ifdef HAVE_LAPACKE
            Vector c(n * n), y = b;
            for (std::size_t i = 0; i < n; ++i) {
                std::fill(a.begin(), a.end(), 0.0);
                row(i, a.data());
                for (std::size_t j = 0; j < n; ++j) c[i + j * n] = a[j];
            }
            std::vector<lapack_int> piv(n);
            const auto N = (lapack_int)n;
            ms = milliseconds([&] { LAPACKE_dgesv_work(LAPACK_COL_MAJOR, N, 1, c.data(), N, piv.data(), y.data(), N); });
            lu.add(ms, error(y, x));
            // A^T is a band matrix with only ku diagonals below the main one: dgbtrf uses it, then dgbtrs solves with the transposed
            const auto K = (lapack_int)std::min(above, n - 1), ld = 2 * K + N;
            Vector ab(std::size_t(ld) * n);
            y = b;
            for (std::size_t i = 0; i < n; ++i) {
                row(i, a.data());
                for (std::size_t j = 0; j < std::min(n, i + w); ++j) ab[i * std::size_t(ld) + std::size_t(K + N - 1) + j - i] = a[j];
            }
            ms = milliseconds([&] {
                LAPACKE_dgbtrf_work(LAPACK_COL_MAJOR, N, N, K, N - 1, ab.data(), ld, piv.data());
                LAPACKE_dgbtrs_work(LAPACK_COL_MAJOR, 'T', N, K, N - 1, 1, ab.data(), ld, piv.data(), y.data(), N);
            });
            band.add(ms, error(y, x));
#endif
        }
        std::printf("%-9s %6zu %3zu  %9.1f", integral ? "integral" : "random", n, above, elements.best);
        ours.print();
        // the window n (ku+2), the multipliers n (ku+1), a row, x and the list of the steps (5 numbers each)
        std::printf(" %8.2f", 8e-6 * double(n) * double(2 * above + 10));
        lu.print();
        std::printf(" %8.2f", 8e-6 * double(n) * double(n));
        band.print();
        std::printf(" %8.2f\n", 8e-6 * double(n) * double(n + 2 * above));
    }
}

int main() {
    std::setvbuf(stdout, nullptr, _IOLBF, 1024);              // each line appears as soon as it is ready
    full_below();
    std::printf("\n");
    bordered();
    return 0;
}

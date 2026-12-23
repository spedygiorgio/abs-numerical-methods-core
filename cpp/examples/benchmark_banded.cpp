// benchmark_banded.cpp - banded and tridiagonal systems: banded.hpp against LAPACK dgbsv and dgtsv, one thread.
// Two kinds of matrices with random entries in [-1, 1]:
//   general     nothing else: the pivots move at almost every step;
//   dominant    kl + ku + 1 added to the diagonal: the pivots stay on the diagonal.
// Time: the best of 5 runs, without the conversion to the storage of LAPACK.  Error: median over 5 matrices of the largest
// error of x divided by the largest |x_j|.  Set OPENBLAS_NUM_THREADS=1.
#include <array>
#include <chrono>
#include <cstdio>
#include <random>

#include "absla/absla.hpp"
#ifdef HAVE_LAPACKE
#include <lapacke.h>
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
    for (std::size_t i = 0; i < y.size(); ++i) e = std::max(e, std::fabs(x[i] - y[i])), s = std::max(s, std::fabs(y[i]));
    return e / s;
}
static double median(Vector v) {
    std::sort(v.begin(), v.end());
    return v[v.size() / 2];
}

struct Measure {
    double best = INFINITY;
    Vector errors;
    void add(double ms, double e) { best = std::min(best, ms), errors.push_back(e); }
    void print() const {
        if (errors.empty()) std::printf("  %8s %9s", "-", "-");
        else std::printf("  %8.1f %9.1e", best, median(errors));
    }
};

int main() {
    std::printf("%-9s %8s %4s %4s  %8s %9s  %8s %9s  %8s %9s  %8s %9s\n", "matrix", "n", "kl", "ku", "ABS band", "error", "dgbsv", "error",
                "ABS tri", "error", "dgtsv", "error");
    for (bool dominant : {false, true})
        for (auto [n, kl, ku] : {std::array<std::size_t, 3>{1000000, 1, 1}, {500000, 2, 2}, {200000, 5, 5}, {100000, 10, 10},
                                 {50000, 20, 20}, {50000, 30, 30}, {20000, 100, 100}}) {
            Measure abs_band, gbsv, abs_tri, gtsv;
            for (unsigned run = 0; run < 5; ++run) {
                std::mt19937 g(run + 1);
                std::uniform_real_distribution<double> d(-1, 1);
                BandMatrix A(n, n, kl, ku);
                for (std::size_t i = 0; i < n; ++i) {
                    for (std::size_t j = A.first(i); j < A.last(i); ++j) A(i, j) = d(g);
                    if (dominant) A(i, i) += double(kl + ku + 1);
                }
                Vector x(n);
                for (double& t : x) t = d(g);
                const Vector b = matvec(A, x);
                BandedResult r;
                double ms = milliseconds([&] { r = solve_banded(A, b); });
                abs_band.add(ms, error(r.x, x));
                Vector lower(n - 1), diagonal(n), upper(n - 1);
                if (kl == 1 && ku == 1) {
                    for (std::size_t i = 0; i < n; ++i) {
                        diagonal[i] = A(i, i);
                        if (i + 1 < n) lower[i] = A(i + 1, i), upper[i] = A(i, i + 1);
                    }
                    ms = milliseconds([&] { r = solve_tridiagonal(lower, diagonal, upper, b); });
                    abs_tri.add(ms, error(r.x, x));
                }
#ifdef HAVE_LAPACKE
                const std::size_t ld = 2 * kl + ku + 1;
                Vector ab(ld * n), c = b;
                for (std::size_t i = 0; i < n; ++i)
                    for (std::size_t j = A.first(i); j < A.last(i); ++j) ab[j * ld + kl + ku + i - j] = A(i, j);
                std::vector<lapack_int> p(n);
                const auto N = (lapack_int)n;
                ms = milliseconds([&] { LAPACKE_dgbsv_work(LAPACK_COL_MAJOR, N, (lapack_int)kl, (lapack_int)ku, 1, ab.data(), (lapack_int)ld, p.data(), c.data(), N); });
                gbsv.add(ms, error(c, x));
                if (kl == 1 && ku == 1) {
                    c = b;
                    ms = milliseconds([&] { LAPACKE_dgtsv_work(LAPACK_COL_MAJOR, N, 1, lower.data(), diagonal.data(), upper.data(), c.data(), N); });
                    gtsv.add(ms, error(c, x));
                }
#endif
            }
            std::printf("%-9s %8zu %4zu %4zu", dominant ? "dominant" : "general", n, kl, ku);
            for (const Measure* t : {&abs_band, &gbsv, &abs_tri, &gtsv}) t->print();
            std::printf("\n");
        }
    return 0;
}

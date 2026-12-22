// benchmark_bodon93.cpp - repeat, on a modern machine, the experiment of Bodon (1993) quoted by
// Spedicato and Xia, "ABS methods for nonlinear optimization", NATO ASI 434 (1994), sec. 4.7:
//
//   "The tested problem has coefficient matrix and solution with random integer entries.
//    Computations were done in single precision."  (Alliant FX/80, 8 processors)
//
//        n    ALGORITHM     ER1    ER2    SEC    MFLOP
//       100   LAPACK        3E-5   1E-6   0.201   3.39
//             LU            5E-5   7E-7   0.100  10.35
//             LUBLOCK       5E-4   9E-7   0.080  11.40
//             MHUANG        7E-7   2E-7   0.240  21.08
//             MHUANGBLOCK   4E-6   2E-7   0.155  19.69
//       500   LAPACK        1E-4   8E-6   6.233  13.43
//             LU            8E-5   2E-6   6.749  18.62
//             LUBLOCK       2E-4   3E-6   3.701  21.17
//             MHUANG        2E-5   4E-7  14.26   35.06
//             MHUANGBLOCK   1E-5   3E-7   4.19   66.41
//
//   ER1 = ||x - x*|| / ||x*||,   ER2 = ||A x - b|| / ||b||.
//
// Here: integers uniform in [-10, 10] for A and x* (the range is not given in the source), b = A x*.
// Single precision is available for LAPACK (sgesv) and for the block modified Huang, which is
// templated on the arithmetic type; the other ABS codes of the library are double only, so the
// table is printed for both precisions.  "Gflop/s" uses each algorithm's NOMINAL operation count
// (LU 2n^3/3, modified Huang in factored form 4n^3, modified Huang with dense H 6n^3), the same
// convention as the MFLOP column of the original table.  Run with OMP_NUM_THREADS=1 and
// OPENBLAS_NUM_THREADS=1 for a single-core comparison.
//
// Usage: benchmark_bodon93 [n1 n2 ...]   (default 100 500 1000)
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <random>
#include <string>
#include <vector>

#include "absla/absla.hpp"
#ifdef HAVE_LAPACKE
#include <lapacke.h>
#endif

using namespace absla;
using Clock = std::chrono::steady_clock;

template <class V>
static double rel_err(const V& x, const Vector& xs) {
    double a = 0, b = 0;
    for (std::size_t i = 0; i < xs.size(); ++i) a += (double(x[i]) - xs[i]) * (double(x[i]) - xs[i]), b += xs[i] * xs[i];
    return std::sqrt(a / b);
}
template <class V>
static double rel_res(const Matrix& A, const V& x, const Vector& b) {
    Vector xd(x.begin(), x.end());
    return residual_norm(A, xd, b) / norm(b);
}

// Time a solver: best of `reps` runs (reps chosen so that small n are measured reliably).
template <class F>
static double best_time(F&& f, int reps) {
    double best = 1e300;
    for (int r = 0; r < reps; ++r) {
        auto t0 = Clock::now();
        f();
        best = std::min(best, std::chrono::duration<double>(Clock::now() - t0).count());
    }
    return best;
}

static void row(const char* name, double er1, double er2, double sec, double flops) {
    std::printf("  %-26s %9.1e %9.1e %10.4f %8.2f\n", name, er1, er2, sec, flops / sec * 1e-9);
}

int main(int argc, char** argv) {
    std::vector<std::size_t> sizes;
    for (int i = 1; i < argc; ++i) sizes.push_back(std::strtoul(argv[i], nullptr, 10));
    if (sizes.empty()) sizes = {100, 500, 1000};

    for (std::size_t n : sizes) {
        std::mt19937 g(1993 + n);
        std::uniform_int_distribution<int> d(-10, 10);
        Matrix A(n, n);
        for (auto& v : A.data) v = d(g);
        Vector xs(n);
        for (auto& v : xs) v = d(g);
        const Vector b = matvec(A, xs);
        const int reps = n <= 200 ? 20 : (n <= 600 ? 3 : 1);
        const double n3 = double(n) * n * n;

        for (int prec = 0; prec < 2; ++prec) {
            std::printf("\nn = %zu, %s precision\n", n, prec == 0 ? "DOUBLE" : "SINGLE");
            std::printf("  %-26s %9s %9s %10s %8s\n", "algorithm", "ER1", "ER2", "seconds", "Gflop/s");
#ifdef HAVE_LAPACKE
            if (prec == 0) {
                Vector x;
                const double t = best_time([&] {
                    Vector a = A.data; x = b; std::vector<lapack_int> ip(n);
                    LAPACKE_dgesv(LAPACK_ROW_MAJOR, n, 1, a.data(), n, ip.data(), x.data(), 1);
                }, reps);
                row("LAPACK dgesv", rel_err(x, xs), rel_res(A, x, b), t, 2 * n3 / 3);
            } else {
                std::vector<float> x;
                const double t = best_time([&] {
                    std::vector<float> a(A.data.begin(), A.data.end()); x.assign(b.begin(), b.end());
                    std::vector<lapack_int> ip(n);
                    LAPACKE_sgesv(LAPACK_ROW_MAJOR, n, 1, a.data(), n, ip.data(), x.data(), 1);
                }, reps);
                row("LAPACK sgesv", rel_err(x, xs), rel_res(A, x, b), t, 2 * n3 / 3);
            }
#endif
            if (prec == 0) {
                ImplicitOptions lu;
                lu.pivoting = Pivoting::None;
                ImplicitResult r;
                double t = best_time([&] { r = solve_implicit(A, b, lu); }, reps);
                row("LU (implicit LU, compact)", rel_err(r.x, xs), rel_res(A, r.x, b), t, 2 * n3 / 3);
                ImplicitOptions lx;
                t = best_time([&] { r = solve_implicit_blocked(A, b, lx, 24); }, reps);
                row("LUBLOCK (blocked LX)", rel_err(r.x, xs), rel_res(A, r.x, b), t, 2 * n3 / 3);
                Result c;
                t = best_time([&] { c = solve(A, b, Method::ModifiedHuang); }, std::min(reps, 3));
                row("MHUANG (dense H)", rel_err(c.x, xs), rel_res(A, c.x, b), t, 6 * n3);
                BlockHuangOptions o1;
                o1.block = 1;
                BlockHuangResult h;
                t = best_time([&] { h = solve_block_huang<double>(A, b, o1); }, reps);
                row("MHUANG (factored, block 1)", rel_err(h.x, xs), rel_res(A, h.x, b), t, 4 * n3);
                BlockHuangOptions o64;
                t = best_time([&] { h = solve_block_huang<double>(A, b, o64); }, reps);
                row("MHUANGBLOCK (block 64)", rel_err(h.x, xs), rel_res(A, h.x, b), t, 4 * n3);
            } else {
                BlockHuangOptions o1;
                o1.block = 1;
                BlockHuangResultT<float> h;
                double t = best_time([&] { h = solve_block_huang<float>(A, b, o1); }, reps);
                row("MHUANG (factored, block 1)", rel_err(h.x, xs), rel_res(A, h.x, b), t, 4 * n3);
                BlockHuangOptions o64;
                t = best_time([&] { h = solve_block_huang<float>(A, b, o64); }, reps);
                row("MHUANGBLOCK (block 64)", rel_err(h.x, xs), rel_res(A, h.x, b), t, 4 * n3);
            }
        }
    }
    return 0;
}

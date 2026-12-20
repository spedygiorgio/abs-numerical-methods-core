// benchmark_limited_memory.cpp - few equations, many unknowns (m << n).
//
// Problem: minimum-norm solution of A x = b, A random m x n.
// Compared:
//   * ABS Huang, limited-memory engine (H = I - sum s_j g_j^T, 2 n m numbers)
//   * ABS StreamingHuang (one vector per equation, n m numbers; rows can be thrown away)
//   * ABS implicit LX, limited-memory engine (a "basic" solution, not minimum norm)
//   * ABS dense engine (n x n Abaffian) when n is small enough
//   * LAPACK dgels (LQ factorisation, minimum-norm solution; overwrites a copy of A, m n numbers)
// Reported: time, extra memory beyond A itself (MB), residual, and difference from dgels.
#include <chrono>
#include <cstdio>

#include "absla/absla.hpp"
#include "../tests/testing.hpp"
#ifdef HAVE_LAPACKE
#include <lapacke.h>
#endif
using namespace absla;
using Clock = std::chrono::steady_clock;
static double since(Clock::time_point t) { return std::chrono::duration<double>(Clock::now() - t).count(); }
static double mb(double doubles) { return doubles * 8.0 / 1e6; }

int main() {
    struct Size { std::size_t m, n; };
    for (Size sz : {Size{50, 2000}, Size{50, 20000}, Size{100, 200000}, Size{200, 200000}, Size{100, 1000000}}) {
        const std::size_t m = sz.m, n = sz.n;
        Matrix A = testing::random_matrix(m, n, 1);
        Vector b = testing::random_vector(m, 2);
        std::printf("\nm = %zu equations, n = %zu unknowns (dense Abaffian would need %.0f MB)\n", m, n, mb((double)n * n));
        Vector xref;
#ifdef HAVE_LAPACKE
        {
            auto t = Clock::now();
            std::vector<double> a = A.data, x(n, 0.0);
            std::copy(b.begin(), b.end(), x.begin());
            LAPACKE_dgels(LAPACK_ROW_MAJOR, 'N', m, n, 1, a.data(), n, x.data(), 1);
            xref = x;
            std::printf("  %-30s %8.3f s   extra memory %8.1f MB   residual %.1e\n", "LAPACK dgels (LQ)", since(t), mb((double)m * n), residual_norm(A, xref, b));
        }
#endif
        auto report = [&](const char* name, double t, double mem, const Vector& x) {
            std::printf("  %-30s %8.3f s   extra memory %8.1f MB   residual %.1e", name, t, mb(mem), residual_norm(A, x, b));
            if (!xref.empty()) std::printf("   |x - x_dgels| %.1e", testing::max_abs_diff(x, xref));
            std::printf("\n");
        };
        { auto t = Clock::now(); auto r = solve_limited_memory(A, b, params::huang()); report("ABS Huang, limited memory", since(t), r.H.memory_doubles(), r.x); }
        { auto t = Clock::now(); StreamingHuang s(n); for (std::size_t i = 0; i < m; ++i) s.add_equation(A.row(i), b[i]); report("ABS StreamingHuang", since(t), s.memory_doubles(), s.x()); }
        { auto t = Clock::now(); auto r = solve_limited_memory(A, b, params::implicit_lu_pivot()); report("ABS LX, limited memory (basic)", since(t), r.H.memory_doubles(), r.x); }
        if (n <= 2000) { auto t = Clock::now(); auto r = solve_generic(A, b, params::huang()); report("ABS Huang, dense n x n engine", since(t), (double)n * n, r.x); }
    }
    return 0;
}

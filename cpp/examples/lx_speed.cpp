// lx_speed.cpp - compares the dense ABS engine, the dense fixed-method code and the COMPACT
// implicit LX on a random n x n system: same answer, very different cost.
//   usage: lx_speed [n]     (default 600)
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <random>

#include "absla/absla.hpp"

using namespace absla;

static double seconds_since(std::chrono::steady_clock::time_point t0) {
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
}

int main(int argc, char** argv) {
    const std::size_t n = argc > 1 ? std::strtoul(argv[1], nullptr, 10) : 600;
    std::mt19937 g(1);
    std::uniform_real_distribution<double> d(-1, 1);
    Matrix A(n, n);
    for (auto& v : A.data) v = d(g);
    Vector xs(n);
    for (auto& v : xs) v = d(g);
    const Vector b = matvec(A, xs);

    std::printf("random %zu x %zu system\n%-34s %10s %14s\n", n, n, "method", "time [s]", "||Ax-b||");
    auto report = [&](const char* name, const Vector& x, double t) {
        std::printf("%-34s %10.3f %14.2e\n", name, t, residual_norm(A, x, b));
    };
    {   auto t0 = std::chrono::steady_clock::now();
        auto r = solve_generic(A, b, params::implicit_lu_pivot());
        report("generic engine (dense H, callbacks)", r.x, seconds_since(t0)); }
    {   auto t0 = std::chrono::steady_clock::now();
        auto r = solve(A, b, Method::ImplicitLUColPivot);
        report("fixed dense implicit LX", r.x, seconds_since(t0)); }
    {   auto t0 = std::chrono::steady_clock::now();
        auto r = solve_lx(A, b);
        report("COMPACT implicit LX", r.x, seconds_since(t0)); }
    return 0;
}

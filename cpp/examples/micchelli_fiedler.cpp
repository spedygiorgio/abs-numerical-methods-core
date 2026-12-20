// Reproduces the test of arXiv math/0105167 (Li, Liu, Del Popolo 2001):
// Micchelli-Fiedler matrix a_ij = |i-j|, b_k = k, n = 1000, solved with
// implicit LU with column pivoting (iLUaPivotC). Also runs the other methods.
#include "absla/absla.hpp"
#include <chrono>
#include <cstdio>
#include <cstdlib>

int main(int argc, char** argv) {
    const std::size_t n = argc > 1 ? std::strtoul(argv[1], nullptr, 10) : 1000;
    absla::Matrix A(n, n);
    absla::Vector b(n);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) A(i, j) = std::fabs(double(i) - double(j));
        b[i] = double(i + 1);
    }
    const struct { absla::Method m; const char* name; } methods[] = {
        {absla::Method::ImplicitLU, "implicit LU"},
        {absla::Method::ImplicitLUColPivot, "implicit LU col pivot"},
        {absla::Method::Huang, "Huang"},
        {absla::Method::ModifiedHuang, "modified Huang"},
    };
    std::printf("Micchelli-Fiedler matrix, n = %zu\n", n);
    std::printf("%-24s %6s %14s %10s\n", "method", "rank", "||Ax-b||", "time [s]");
    for (auto& mm : methods) {
        auto t0 = std::chrono::steady_clock::now();
        auto r = absla::solve(A, b, mm.m);
        double t = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        std::printf("%-24s %6zu %14.3e %10.3f%s\n", mm.name, r.rank, absla::residual_norm(A, r.x, b), t,
                    r.compatible ? "" : "  (incompatible!)");
    }
}

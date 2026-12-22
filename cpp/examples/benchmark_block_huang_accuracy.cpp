// benchmark_block_huang_accuracy.cpp - accuracy of the block modified Huang (block_huang.hpp) on
// ill-conditioned systems, for several block sizes.
//
// A = U D V with singular values from 1 to 1/cond (geometric progression), U and V random orthogonal,
// n = 100, known solution.  Printed, as medians of 11 systems:
//   error   ||x - x*|| / ||x*||
//   orth    max |q_s^T q_t - (s == t)|: loss of orthogonality of the basis Q
// The reprojection on the whole basis inside the block keeps both independent of the block size.
// The last table gives the time on n = 1000, for a well- and an ill-conditioned matrix (the second one
// needs the extra reprojection for most rows).
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <random>
#include <vector>

#include "absla/block_huang.hpp"

using namespace absla;

static Matrix with_condition(std::size_t n, double cond, std::size_t reflections, std::mt19937& g) {
    Matrix A(n, n);
    for (std::size_t i = 0; i < n; ++i) A(i, i) = std::pow(cond, -double(i) / double(n - 1));
    std::normal_distribution<double> d;
    for (std::size_t rep = 0; rep < reflections; ++rep)
        for (int side = 0; side < 2; ++side) {                 // Householder reflection, left then right
            Vector u(n);
            for (auto& t : u) t = d(g);
            const double f = 2 / dot(u, u);
            const Vector w = side == 0 ? matTvec(A, u) : matvec(A, u);
            const Vector &l = side == 0 ? u : w, &r = side == 0 ? w : u;
            for (std::size_t i = 0; i < n; ++i)
                for (std::size_t j = 0; j < n; ++j) A(i, j) -= f * l[i] * r[j];
        }
    return A;
}
static double median(Vector v) {
    std::sort(v.begin(), v.end());
    return v[v.size() / 2];
}

int main() {
    std::mt19937 g(1993);
    std::normal_distribution<double> d;
    const std::size_t n = 100;
    const std::vector<std::size_t> blocks = {1, 2, 8, 32, 64};
    std::printf("n = %zu, error / orth\n  %8s", n, "cond");
    for (std::size_t k : blocks) std::printf("      block %-7zu", k);
    std::printf("\n");
    for (double cond : {1e2, 1e6, 1e10, 1e14}) {
        std::vector<Vector> e(blocks.size()), o(blocks.size());
        for (int rep = 0; rep < 11; ++rep) {
            const Matrix A = with_condition(n, cond, n, g);
            Vector xs(n);
            for (auto& v : xs) v = d(g);
            const Vector b = matvec(A, xs);
            for (std::size_t q = 0; q < blocks.size(); ++q) {
                BlockHuangOptions opt;
                opt.block = blocks[q];
                opt.dep_tol = 0;                               // keep every row
                const BlockHuangResult R = solve_block_huang(A, b, opt);
                double err = 0, orth = 0;
                for (std::size_t i = 0; i < n; ++i) err += (R.x[i] - xs[i]) * (R.x[i] - xs[i]);
                for (std::size_t s = 0; s < R.Q.size(); ++s)
                    for (std::size_t t = 0; t <= s; ++t)
                        orth = std::max(orth, std::fabs(dot(R.Q[s], R.Q[t]) - (s == t)));
                e[q].push_back(std::sqrt(err) / norm(xs)), o[q].push_back(orth);
            }
        }
        std::printf("  %8.0e", cond);
        for (std::size_t q = 0; q < blocks.size(); ++q) std::printf("  %8.1e/%8.1e", median(e[q]), median(o[q]));
        std::printf("\n");
    }
    std::printf("\nn = 1000, block 64, seconds (best of 3)\n");
    for (double cond : {1e2, 1e14}) {
        const Matrix A = with_condition(1000, cond, 20, g);
        const Vector b = matvec(A, Vector(1000, 1.0));
        BlockHuangOptions opt;
        opt.dep_tol = 0;
        double best = 1e300;
        for (int rep = 0; rep < 3; ++rep) {
            const auto t0 = std::chrono::steady_clock::now();
            solve_block_huang(A, b, opt);
            best = std::min(best, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
        }
        std::printf("  cond %.0e: %.3f\n", cond, best);
    }
    return 0;
}

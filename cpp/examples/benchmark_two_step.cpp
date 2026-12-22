// benchmark_two_step.cpp - the methods with two equations per step (two_step.hpp) against the
// one-equation implicit LX, the block modified Huang and LAPACK.
//
//   Table 1  operation counts, against the formulas of the papers
//   Table 2  speed and accuracy on random systems
//   Table 3  accuracy on ill-conditioned systems (prescribed condition number)
//   Table 4  one residual much smaller than the other: residual scaling against rotation
//   Table 5  growth of the iterates with the two pivoting rules of the rank-two update
//
// Run with OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 for a single-core comparison.
// Usage: benchmark_two_step [n1 n2 ...]   (sizes of table 2, default 200 500 1000)
#include <algorithm>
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
using Solver = std::function<Vector(const Matrix&, const Vector&)>;
struct Method_ { std::string name; Solver run; };

static TwoStepOptions options(TwoStepVariant v, PairScaling s, TwoStepPivot p = TwoStepPivot::Sequential) {
    TwoStepOptions o;
    o.variant = v, o.scaling = s, o.pivot = p;
    o.dep_tol = 0;                         // never drop an equation: we compare accuracy, not rank decisions
    return o;
}
static Solver two_step(TwoStepOptions o) {
    return [o](const Matrix& A, const Vector& b) { return solve_two_step(A, b, o).x; };
}
static Solver huang(std::size_t block) {
    return [block](const Matrix& A, const Vector& b) {
        BlockHuangOptions o;
        o.block = block, o.dep_tol = 0;
        return solve_block_huang(A, b, o).x;
    };
}

static std::vector<Method_> methods() {
    const auto V1 = TwoStepVariant::TwoRankOne, V2 = TwoStepVariant::RankTwo;
    const auto S = PairScaling::Residuals, R = PairScaling::Rotation;
    std::vector<Method_> v = {
        {"ASA17, paper scaling", two_step(options(V1, S))},
        {"ASA17, rotation", two_step(options(V1, R))},
        {"AMP04, paper scaling, max minor", two_step(options(V2, S, TwoStepPivot::MaxMinor))},
        {"AMP04, rotation, max minor", two_step(options(V2, R, TwoStepPivot::MaxMinor))},
        {"AMP04, rotation, sequential", two_step(options(V2, R))},
        {"implicit LX (1 equation)", [](const Matrix& A, const Vector& b) {
             ImplicitOptions o; o.dep_tol = 0; return solve_implicit(A, b, o).x; }},
        {"block mod. Huang, block 1", huang(1)},
        {"block mod. Huang, block 2", huang(2)},
        {"block mod. Huang, block 64", huang(64)}};
#ifdef HAVE_LAPACKE
    v.push_back({"LAPACK dgesv", [](const Matrix& A, const Vector& b) {
        Vector a = A.data, x = b;
        const lapack_int n = lapack_int(A.rows);
        std::vector<lapack_int> ip(A.rows);
        LAPACKE_dgesv(LAPACK_ROW_MAJOR, n, 1, a.data(), n, ip.data(), x.data(), 1);
        return x;
    }});
#endif
    return v;
}

static Matrix random_uniform(std::size_t m, std::size_t n, std::mt19937& g) {
    std::uniform_real_distribution<double> d(-1, 1);
    Matrix A(m, n);
    for (auto& v : A.data) v = d(g);
    return A;
}
static Vector random_vec(std::size_t n, std::mt19937& g) { return random_uniform(1, n, g).data; }

static double error(const Vector& x, const Vector& xs) {
    double a = 0;
    for (std::size_t i = 0; i < x.size(); ++i) a += (x[i] - xs[i]) * (x[i] - xs[i]);
    return std::sqrt(a) / norm(xs);
}
static double median(Vector v) {
    std::sort(v.begin(), v.end());
    return v[v.size() / 2];
}

// n x n matrix U D V with singular values from 1 to 1/cond (geometric), U and V products of
// random Householder reflections.
static Matrix with_condition(std::size_t n, double cond, std::mt19937& g) {
    Matrix A(n, n);
    for (std::size_t i = 0; i < n; ++i) A(i, i) = std::pow(cond, -double(i) / double(n - 1));
    std::normal_distribution<double> d;
    for (std::size_t rep = 0; rep < n; ++rep) {
        Vector u(n);
        for (auto& t : u) t = d(g);
        const double uu = dot(u, u);
        Vector w = matTvec(A, u);                              // left reflection
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = 0; j < n; ++j) A(i, j) -= 2 * u[i] * w[j] / uu;
        for (auto& t : u) t = d(g);
        const double uu2 = dot(u, u);
        w = matvec(A, u);                                      // right reflection
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = 0; j < n; ++j) A(i, j) -= 2 * w[i] * u[j] / uu2;
    }
    return A;
}

int main(int argc, char** argv) {
    std::vector<std::size_t> sizes;
    for (int i = 1; i < argc; ++i) sizes.push_back(std::strtoul(argv[i], nullptr, 10));
    if (sizes.empty()) sizes = {200, 500, 1000};
    const std::vector<Method_> all = methods();
    std::mt19937 g(2004);

    // ---- 1 ----
    std::printf("Table 1. Multiplications / n^3, n = 400 (measured with compact storage, H_1 = I)\n");
    std::printf("  %5s %9s %9s %9s | %9s %9s %9s\n", "m", "ASA17", "AMP04 seq", "AMP04 max", "ASA form.", "AMP form.", "Huang f.");
    for (std::size_t m : {100, 200, 300, 400}) {
        const std::size_t n = 400;
        const Matrix A = random_uniform(m, n, g);
        const Vector b = random_vec(m, g);
        const double n3 = double(n) * n * n, M = double(m), N = double(n);
        auto cnt = [&](TwoStepOptions o) { return solve_two_step(A, b, o).multiplications / n3; };
        std::printf("  %5zu %9.3f %9.3f %9.3f | %9.3f %9.3f %9.3f\n", m,
                    cnt(options(TwoStepVariant::TwoRankOne, PairScaling::Rotation)),
                    cnt(options(TwoStepVariant::RankTwo, PairScaling::Rotation)),
                    cnt(options(TwoStepVariant::RankTwo, PairScaling::Rotation, TwoStepPivot::MaxMinor)),
                    (N * M * M - 2 * M * M * M / 3) / n3,                          // ASA17, Remark 5.1
                    (3 * M * N * N - 1.75 * M * M * N + M * M * M / 6) / n3,       // AMP04, sec. 4 (dense H)
                    1.5 * M * N * N / n3);                                         // Huang, dense H
    }

    // ---- 2 ----
    std::printf("\nTable 2. Random square systems, entries uniform in [-1,1] (median error of 5 systems, best time)\n");
    for (std::size_t n : sizes) {
        std::printf("  n = %zu %27s %10s %10s %10s\n", n, "", "error", "residual", "seconds");
        std::vector<Matrix> As;
        std::vector<Vector> xs;
        for (int k = 0; k < 5; ++k) As.push_back(random_uniform(n, n, g)), xs.push_back(random_vec(n, g));
        for (const Method_& me : all) {
            Vector e, r;
            double best = 1e300;
            for (int k = 0; k < 5; ++k) {
                const Vector b = matvec(As[k], xs[k]);
                const auto t0 = Clock::now();
                const Vector x = me.run(As[k], b);
                best = std::min(best, std::chrono::duration<double>(Clock::now() - t0).count());
                e.push_back(error(x, xs[k])), r.push_back(residual_norm(As[k], x, b) / norm(b));
            }
            std::printf("  %-34s %10.1e %10.1e %10.4f\n", me.name.c_str(), median(e), median(r), best);
        }
    }

    // ---- 3 ----
    const std::vector<double> conds = {1e2, 1e6, 1e10, 1e14};
    std::printf("\nTable 3. Prescribed condition number, n = 100: relative error, median of 21 systems\n  %-34s", "");
    for (double c : conds) std::printf(" %9.0e", c);
    std::printf("\n");
    std::vector<std::vector<double>> med(all.size());
    for (double c : conds) {
        std::vector<Vector> e(all.size());
        for (int k = 0; k < 21; ++k) {
            const Matrix A = with_condition(100, c, g);
            const Vector x = random_vec(100, g), b = matvec(A, x);
            for (std::size_t q = 0; q < all.size(); ++q) e[q].push_back(error(all[q].run(A, b), x));
        }
        for (std::size_t q = 0; q < all.size(); ++q) med[q].push_back(median(e[q]));
    }
    for (std::size_t q = 0; q < all.size(); ++q) {
        std::printf("  %-34s", all[q].name.c_str());
        for (double v : med[q]) std::printf(" %9.1e", v);
        std::printf("\n");
    }

    // ---- 4 ----  x* is moved so that a_k^T x* = delta: from x0 = 0 the residual of equation k is
    // -delta, the other residual of the pair is of order 1.
    const std::vector<double> deltas = {1e-2, 1e-4, 1e-8, 1e-12, 1e-16, 0};
    for (std::size_t k : {0, 1}) {
        std::printf("\nTable 4%c. Well-conditioned A (n = 100), residual of equation %zu = delta: median error of 21\n  %-34s",
                    k ? 'b' : 'a', k + 1, "delta");
        for (double d : deltas) std::printf(" %9.0e", d);
        std::printf("\n");
        std::vector<std::vector<Vector>> e(all.size(), std::vector<Vector>(deltas.size()));
        for (int rep = 0; rep < 21; ++rep) {
            Matrix A = random_uniform(100, 100, g);
            for (std::size_t i = 0; i < 100; ++i) A(i, i) += 10;
            const Vector x0 = random_vec(100, g);
            for (std::size_t t = 0; t < deltas.size(); ++t) {
                Vector x = x0;
                const Vector a(A.row(k), A.row(k) + 100);
                for (int twice = 0; twice < 2; ++twice) {
                    const double f = (dot(a, x) - deltas[t]) / dot(a, a);
                    for (std::size_t j = 0; j < 100; ++j) x[j] -= f * a[j];
                }
                Vector b = matvec(A, x);
                b[k] = deltas[t];
                for (std::size_t q = 0; q < all.size(); ++q) e[q][t].push_back(error(all[q].run(A, b), x));
            }
        }
        for (std::size_t q = 0; q < all.size(); ++q) {
            std::printf("  %-34s", all[q].name.c_str());
            for (std::size_t t = 0; t < deltas.size(); ++t) std::printf(" %9.1e", median(e[q][t]));
            std::printf("\n");
        }
    }

    // ---- 5 ----
    std::printf("\nTable 5. Rank-two update with rotation, random systems: largest entry of all the iterates x_i\n"
                "  (the solution has entries in [-1,1]) and relative error, median of 11\n"
                "  %5s | %10s %10s | %10s %10s\n", "n", "seq: max", "error", "minor: max", "error");
    for (std::size_t n : {100, 200, 400, 800}) {
        Vector v[4];
        for (int rep = 0; rep < 11; ++rep) {
            const Matrix A = random_uniform(n, n, g);
            const Vector x = random_vec(n, g), b = matvec(A, x);
            for (int p = 0; p < 2; ++p) {
                const TwoStepResult R = solve_two_step(A, b, options(TwoStepVariant::RankTwo, PairScaling::Rotation,
                                                                     p ? TwoStepPivot::MaxMinor : TwoStepPivot::Sequential));
                v[2 * p].push_back(R.largest_iterate);
                v[2 * p + 1].push_back(error(R.x, x));
            }
        }
        std::printf("  %5zu | %10.1e %10.1e | %10.1e %10.1e\n", n, median(v[0]), median(v[1]), median(v[2]), median(v[3]));
    }
    return 0;
}

// benchmark_inequalities.cpp - systems of linear inequalities (linear_inequalities.hpp).
//
//   benchmark_inequalities              the tables of docs/LINEAR_INEQUALITIES.md
//   benchmark_inequalities --write DIR  also writes the systems of table 2, for
//                                       scripts/inequalities_vs_highs.py
//
// Table 1: how often the stopping rule printed in the paper gives a wrong answer.
// Table 2: time of the active-set method and of the parallel blocks.
// Table 3: the factor d of the explicit solution.
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <limits>
#include <random>
#include <string>

#include "absla/absla.hpp"
using namespace absla;

// C x <= d with uniform entries in [-1,1].  There is a point with all the slacks >= 0, about half of
// them zero.  With `impossible`, one more inequality contradicts a combination of the first three by 1e-3.
struct System { Matrix C; Vector d; };
static System make(std::size_t k, std::size_t n, bool impossible, unsigned seed) {
    std::mt19937 g(seed);
    std::uniform_real_distribution<double> u(-1, 1);
    System s{Matrix(k, n), Vector(k)};
    for (double& v : s.C.data) v = u(g);
    Vector x(n);
    for (double& v : x) v = u(g);
    s.d = matvec(s.C, x);
    for (double& v : s.d) v += 0.05 * std::max(0.0, u(g));
    if (impossible) {
        for (std::size_t j = 0; j < n; ++j) s.C(k - 1, j) = -s.C(0, j) - 2 * s.C(1, j) - s.C(2, j);
        s.d[k - 1] = -s.d[0] - 2 * s.d[1] - s.d[2] - 1e-3;
    }
    return s;
}

// The ABS-MPVT algorithm as printed, with groups of coordinates as blocks and exact minimisations.
// 1: it finds a solution;  0: it stops at SC and declares the system impossible;  -1: still going
// after 200 iterations.
static int published_rule(const Matrix& C, const Vector& d, std::size_t p) {
    const std::size_t k = C.rows, n = C.cols, width = (n + p - 1) / p;
    Vector q(n, 0.0), value(k);
    for (int iteration = 0; iteration < 200; ++iteration) {
        const Vector cq = matvec(C, q);
        for (std::size_t i = 0; i < k; ++i) value[i] = cq[i] - d[i];
        if (*std::max_element(value.begin(), value.end()) <= 1e-10) return 1;
        std::vector<Vector> move{q};                          // the columns of B: q and the p moves
        for (std::size_t first = 0; first < n; first += width) {
            const std::size_t count = std::min(width, n - first);
            Matrix G(k, count);
            for (std::size_t i = 0; i < k; ++i) std::copy(C.row(i) + first, C.row(i) + first + count, G.row(i));
            const detail::MinimaxResult r = detail::minimize_max(G, value, 10000);
            if (norm(r.y) == 0) return 0;                     // SB.2: 0 in the subdifferential -> SC, f > 0
            Vector v(n, 0.0);
            std::copy(r.y.begin(), r.y.end(), v.begin() + static_cast<std::ptrdiff_t>(first));
            move.push_back(v);
        }
        Matrix G(k, move.size());                             // SB.3, exact
        for (std::size_t c = 0; c < move.size(); ++c) {
            const Vector g = matvec(C, move[c]);
            for (std::size_t i = 0; i < k; ++i) G(i, c) = g[i];
        }
        const detail::MinimaxResult r = detail::minimize_max(G, value, 10000);
        for (std::size_t c = 0; c < move.size(); ++c)
            for (std::size_t j = 0; j < n; ++j) q[j] += r.y[c] * move[c][j];
    }
    return -1;
}

// An "impossible" answer is accepted only with its proof:  C^T lambda = 0, lambda >= 0, d^T lambda = -1.
static bool proved(const System& s, const InequalityResult& r) {
    if (r.status != InequalityResult::Status::Infeasible) return false;
    double terms = 0;
    for (double v : r.lambda) {
        if (v < 0) return false;
        terms = std::max(terms, v);
    }
    return norm(matTvec(s.C, r.lambda)) < 1e-11 * terms && dot(s.d, r.lambda) < -0.5;
}

static double seconds(const System& s, const InequalityOptions& opt, InequalityResult& r) {
    double best = std::numeric_limits<double>::infinity();
    for (int t = 0; t < 3; ++t) {
        const auto t0 = std::chrono::steady_clock::now();
        r = solve_linear_inequalities(s.C, s.d, opt);
        best = std::min(best, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
    }
    return best;
}

int main(int argc, char** argv) {
    const std::string dir = argc == 3 && !std::strcmp(argv[1], "--write") ? argv[2] : "";

    std::printf("1. Systems WITH solutions, 200 for each row: how many are declared impossible\n");
    std::printf("%6s %6s %4s | %15s %12s | %15s %15s\n", "k", "n", "p", "published rule", "unfinished", "blocks (ours)", "active set");
    for (std::size_t n : {4, 10, 20})
        for (std::size_t ratio : {1, 2, 4}) {
            int wrong[3] = {0, 0, 0}, unfinished = 0;
            for (unsigned seed = 0; seed < 200; ++seed) {
                const System s = make(ratio * n, n, false, 1000 + seed);
                const int answer = published_rule(s.C, s.d, 2);
                wrong[0] += answer == 0;
                unfinished += answer < 0;
                InequalityOptions opt;
                opt.blocks = 2;
                opt.stage_two = InequalityOptions::StageTwo::ParallelBlocks;
                wrong[1] += !solve_linear_inequalities(s.C, s.d, opt).ok();
                wrong[2] += !solve_linear_inequalities(s.C, s.d).ok();
            }
            std::printf("%6zu %6zu %4d | %15d %12d | %15d %15d\n", ratio * n, n, 2, wrong[0], unfinished, wrong[1], wrong[2]);
        }

    std::printf("\n2. Time in milliseconds (best of 3).  f = feasible, i = impossible by 1e-3\n");
    std::printf("%6s %6s   | %10s %7s | %10s %7s %6s %s\n", "k", "n", "active set", "steps", "4 blocks", "steps", "iter.", "finished by the active set");
    for (std::size_t n : {25, 50, 100, 200})
        for (std::size_t ratio : {2, 5, 20})
            for (int impossible = 0; impossible < 2; ++impossible) {
                const std::size_t k = ratio * n;
                const System s = make(k, n, impossible != 0, 77);
                if (!dir.empty()) {                           // k, n, impossible, then C and d by rows, as doubles
                    std::ofstream f(dir + "/ineq_" + std::to_string(k) + "_" + std::to_string(n) + (impossible ? "_i.bin" : "_f.bin"), std::ios::binary);
                    f.write(reinterpret_cast<const char*>(s.C.data.data()), static_cast<std::streamsize>(8 * s.C.data.size()));
                    f.write(reinterpret_cast<const char*>(s.d.data()), static_cast<std::streamsize>(8 * s.d.size()));
                }
                InequalityOptions blocks;
                blocks.stage_two = InequalityOptions::StageTwo::ParallelBlocks;
                InequalityResult a, b;
                const double ta = seconds(s, {}, a), tb = seconds(s, blocks, b);
                const bool right = impossible ? proved(s, a) && proved(s, b) : a.ok() && b.ok();
                std::printf("%6zu %6zu %c | %10.2f %7zu | %10.2f %7zu %6zu %s%s\n", k, n, impossible ? 'i' : 'f', 1e3 * ta, a.steps,
                            1e3 * tb, b.steps, b.outer, b.finished_by_active_set ? "yes" : "no", right ? "" : "   WRONG ANSWER");
            }

    std::printf("\n3. The factor d = |det(W^T H_1 A^T)| of the explicit solution, m = n (implicit LX)\n");
    for (std::size_t n : {10, 100, 200, 400}) {
        const System s = make(n, n, false, 5);
        ImplicitOptions opt;
        opt.factors = true;
        const ImplicitResult r = solve_implicit(s.C, s.d, opt);
        double log10d = 0;
        for (std::size_t i = 0; i < n; ++i) log10d += std::log10(std::fabs(r.L(i, i)));
        std::printf("   n = %3zu:  d = 10^%.0f%s\n", n, log10d, log10d > 308 ? "   (does not fit in a double)" : "");
    }
    return 0;
}

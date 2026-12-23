// benchmark_randomised.cpp - randomised ABS methods (randomised.hpp) against LSQR, Craig and randomised Kaczmarz.
// Compatible systems with known solution; every method stops when ||b - A x|| <= 1e-6 ||b||, one thread.
// Printed: passes (multiplications with elements of A / nnz), all the multiplications in millions, ms.  Median of 5 seeds.
// Usage: benchmark_randomised [matrix.mtx ...]   (Matrix Market files, transposed if they have more columns than rows;
// only the best choices of v are tried)
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdio>
#include <string>

#include "absla/absla.hpp"
using namespace absla;

namespace {

SparseMatrix gaussian(std::size_t m, std::size_t n, double cond, unsigned seed) {   // columns scaled from 1 to 1/cond, then mixed
    std::mt19937 g(seed);
    std::normal_distribution<double> d;
    Matrix A(m, n);
    for (double& t : A.data) t = d(g);
    if (cond > 1) {
        for (std::size_t j = 0; j < n; ++j) {
            const double s = std::pow(cond, -double(j) / double(n - 1));
            for (std::size_t i = 0; i < m; ++i) A(i, j) *= s;
        }
        for (int k = 0; k < 3; ++k) {                                                  // reflections I - 2 u u^T / u^T u from the right
            Vector u(n);
            for (double& t : u) t = d(g);
            const double uu = dot(u, u);
            for (std::size_t i = 0; i < m; ++i) {
                const double c = 2 * dot(A.row(i), u.data(), n) / uu;
                for (std::size_t j = 0; j < n; ++j) A(i, j) -= c * u[j];
            }
        }
    }
    return SparseMatrix::from_dense(A);
}

SparseMatrix read(const std::string& path) {
    SparseMatrix A = read_matrix_market(path);
    if (A.rows >= A.cols) return A;
    std::vector<std::tuple<std::size_t, std::size_t, double>> t;
    for (std::size_t i = 0; i < A.rows; ++i)
        for (std::size_t q = A.row_ptr[i]; q < A.row_ptr[i + 1]; ++q) t.emplace_back(A.col[q], i, A.val[q]);
    return SparseMatrix::from_triplets(A.cols, A.rows, std::move(t));
}

}  // namespace

int main(int argc, char** argv) {
    struct Problem { std::string name; SparseMatrix A; };
    std::vector<Problem> problems;
    if (argc > 1) {
        for (int k = 1; k < argc; ++k) problems.push_back({argv[k], read(argv[k])});
    } else {
        problems.push_back({"dense 5000 x 100, well conditioned", gaussian(5000, 100, 1, 1)});
        problems.push_back({"dense 5000 x 100, condition 100", gaussian(5000, 100, 100, 2)});
        problems.push_back({"dense 1000 x 300, well conditioned", gaussian(1000, 300, 1, 3)});
        problems.push_back({"sparse 20000 x 500, 10 per row", problems::random_sparse(20000, 500, 10, 4)});
        problems.push_back({"sparse 900 x 600, 10 per row", problems::random_sparse(900, 600, 10, 5)});
        problems.push_back({"Poisson 2D, n = 400", problems::poisson2d(20)});
    }
    for (const Problem& P : problems) {
        const std::size_t m = P.A.rows, n = P.A.cols;
        const double nnz = double(P.A.nnz());
        std::mt19937 g(1);
        std::normal_distribution<double> d;
        Vector x(n);
        for (double& t : x) t = d(g);
        const Vector b = matvec(P.A, x);
        std::printf("\n%s: %zu x %zu, %.0f nonzeros\n%-44s %9s %10s %9s\n", P.name.c_str(), m, n, nnz, "", "passes", "10^6 mult", "ms");
        // LSQR stops on ||A^T r||: its tolerance is lowered until the residual is small enough.
        const auto krylov = [&](const char* name, double vectors, const auto& solver) {
            for (double tol = 1e-6; tol > 1e-15; tol /= 3) {
                IterativeOptions o;
                o.tol = tol;
                o.max_iter = 20000;
                const IterativeResult r = solver(P.A, b, o);
                Vector res = matvec(P.A, r.x);
                for (std::size_t i = 0; i < m; ++i) res[i] -= b[i];
                if (norm(res) > 1e-6 * norm(b)) continue;
                std::printf("%-44s %9.1f %10.1f %9.1f\n", name, double(r.matvecs), (double(r.matvecs) * nnz + double(r.iterations) * vectors) / 1e6,
                            1e3 * r.seconds);
                return;
            }
            std::printf("%-44s %9s\n", name, "-");
        };
        krylov("LSQR", 3.0 * double(m + n), [](const auto&... a) { return lsqr(a...); });
        krylov("Craig", 2.0 * double(m) + 3.0 * double(n), [](const auto&... a) { return craig(a...); });

        const auto random = [&](const std::string& name, Sketch sketch, std::size_t block, std::size_t memory) {
            if (memory > 100000 && n > 2000) return;                                     // too slow
            if (sketch == Sketch::Row && memory > 1 && argc > 1) return;                // the same
            if (argc > 1 && block < 100 && sketch == Sketch::ResidualBlock) return;     // the same
            std::vector<std::array<double, 3>> all;
            for (std::uint64_t seed = 1; seed <= 5; ++seed) {
                RandomisedOptions o;
                o.tol = 1e-6, o.block = std::min(m, block), o.memory = memory, o.seed = seed, o.max_passes = 1000;
                const auto t0 = std::chrono::steady_clock::now();
                const RandomisedResult r = solve_randomised(P.A, b, sketch, o);
                const double ms = 1e3 * std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
                if (!r.converged) break;
                all.push_back({r.passes, r.operations / 1e6, ms});
            }
            if (all.size() < 5) {
                std::printf("%-44s %9s\n", name.c_str(), "-");
            } else {
                std::array<double, 3> median{};
                for (std::size_t k = 0; k < 3; ++k) {
                    std::sort(all.begin(), all.end(), [k](const auto& a, const auto& c) { return a[k] < c[k]; });
                    median[k] = all[2][k];
                }
                std::printf("%-44s %9.1f %10.1f %9.1f\n", name.c_str(), median[0], median[1], median[2]);
            }
            std::fflush(stdout);
        };
        const auto label = [](std::size_t K) { return K > 100000 ? std::string("all") : std::to_string(K); };
        const std::size_t memories[] = {1, 10, 50, std::size_t(1) << 40};
        for (std::size_t K : memories) random((K == 1 ? "randomised Kaczmarz (row, memory 1)" : "row, memory " + label(K)), Sketch::Row, 1, K);
        if (argc == 1) {
            for (std::size_t K : memories) random("greedy row among 50, memory " + label(K), Sketch::GreedyRow, 50, K);
            for (std::size_t K : memories) random("Gaussian block of 50, memory " + label(K), Sketch::GaussianBlock, 50, K);
        }
        for (std::size_t s : {std::size_t(50), m / 10, m / 2})
            for (std::size_t K : memories) random("residual block of " + std::to_string(s) + ", memory " + label(K), Sketch::ResidualBlock, s, K);
        random("residual, all the rows, memory 2", Sketch::ResidualBlock, m, 2);
    }
    return 0;
}

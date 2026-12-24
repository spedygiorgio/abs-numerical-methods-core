// benchmark_sparse_secant.cpp - quasi-Newton updates with sparsity and symmetry (sparse_secant.hpp).
//   1. Minimisation of functions with a sparse Hessian: gradients and time needed with each way to approximate the Hessian.
//   2. Cost of one update.
//   3. How much the elements grow when a positive definite matrix is wanted: the method of section 4 of Spedicato and Zhao (1993), and
//      ours (make_definite).
#include <chrono>
#include <cstdio>
#include <functional>
#include <random>
#include <string>

#include "absla/sparse_secant.hpp"
using namespace absla;

namespace {

double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
using Triplets = std::vector<std::tuple<std::size_t, std::size_t, double>>;

SparseMatrix band(std::size_t n, std::size_t width) {
    Triplets t;
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = i > width ? i - width : 0; j < std::min(n, i + width + 1); ++j) t.emplace_back(i, j, 1.0);
    return SparseMatrix::from_triplets(n, n, t);
}
SparseMatrix grid(std::size_t s) {
    Triplets t;
    for (std::size_t i = 0; i < s; ++i)
        for (std::size_t j = 0; j < s; ++j) {
            const std::size_t k = i * s + j;
            t.emplace_back(k, k, 1.0);
            if (i) t.emplace_back(k, k - s, 1.0), t.emplace_back(k - s, k, 1.0);
            if (j) t.emplace_back(k, k - 1, 1.0), t.emplace_back(k - 1, k, 1.0);
        }
    return SparseMatrix::from_triplets(s * s, s * s, t);
}

struct Problem {
    std::string name;
    std::function<double(const Vector&, Vector&)> f;     // value, and gradient into the second argument
    SparseMatrix pattern;
    Vector x0;
};

double rosenbrock(const Vector& x, Vector& g) {
    double f = 0;
    std::fill(g.begin(), g.end(), 0.0);
    for (std::size_t i = 0; i + 1 < x.size(); ++i) {
        const double a = x[i + 1] - x[i] * x[i], b = 1 - x[i];
        f += 100 * a * a + b * b;
        g[i + 1] += 200 * a, g[i] -= 400 * a * x[i] + 2 * b;
    }
    return f;
}
// Sum of the squares of Broyden's tridiagonal equations.
double broyden(const Vector& x, Vector& g) {
    const std::size_t n = x.size();
    double f = 0;
    std::fill(g.begin(), g.end(), 0.0);
    for (std::size_t i = 0; i < n; ++i) {
        const double v = (3 - 2 * x[i]) * x[i] - (i ? x[i - 1] : 0) - (i + 1 < n ? 2 * x[i + 1] : 0) + 1;
        f += v * v;
        g[i] += 2 * v * (3 - 4 * x[i]);
        if (i) g[i - 1] -= 2 * v;
        if (i + 1 < n) g[i + 1] -= 4 * v;
    }
    return f;
}
double engval(const Vector& x, Vector& g) {
    double f = 0;
    std::fill(g.begin(), g.end(), 0.0);
    for (std::size_t i = 0; i + 1 < x.size(); ++i) {
        const double a = x[i] * x[i] + x[i + 1] * x[i + 1];
        f += a * a - 4 * x[i] + 3;
        g[i] += 4 * a * x[i] - 4, g[i + 1] += 4 * a * x[i + 1];
    }
    return f;
}
// Differences between neighbours on a square grid, zero outside, plus an exponential at each point.
double membrane(const Vector& x, Vector& g) {
    const std::size_t s = std::size_t(std::lround(std::sqrt(double(x.size()))));
    const double h = 5.0 / double((s + 1) * (s + 1));
    double f = 0;
    std::fill(g.begin(), g.end(), 0.0);
    for (std::size_t line = 0; line < s; ++line)
        for (int way = 0; way < 2; ++way)
            for (std::size_t i = 0; i <= s; ++i) {
                const auto at = [&](std::size_t q) { return way ? line * s + q : q * s + line; };
                const double w = (i < s ? x[at(i)] : 0) - (i ? x[at(i - 1)] : 0);
                f += 0.5 * w * w;
                if (i < s) g[at(i)] += w;
                if (i) g[at(i - 1)] -= w;
            }
    for (std::size_t k = 0; k < x.size(); ++k) f += h * (std::exp(x[k]) - 20 * x[k]), g[k] += h * (std::exp(x[k]) - 20);
    return f;
}

const char* const names[] = {"differences", "least change", "explicit", "explicit, order of the paper"};

void minimise() {
    std::printf("1. Minimisation.  \"gradients\" = evaluations of f and its gradient; * = not converged in 1000 iterations\n");
    std::vector<Problem> problems;
    problems.push_back({"chained Rosenbrock", rosenbrock, band(100, 1), Vector(100, -1.0)});
    for (std::size_t n : {std::size_t(1000), std::size_t(10000)}) {
        problems.push_back({"Broyden tridiagonal, squares", broyden, band(n, 2), Vector(n, -1.0)});
        problems.push_back({"Engval 1", engval, band(n, 1), Vector(n, 2.0)});
    }
    for (std::size_t s : {std::size_t(30), std::size_t(100)}) problems.push_back({"membrane + exponential", membrane, grid(s), Vector(s * s, 0.0)});
    for (int identity = 0; identity < 2; ++identity) {
        std::printf("\n   First matrix: %s\n", identity ? "the identity" : "by differences of gradients");
        std::printf("   %-30s %6s  %-30s %10s %10s %14s %9s\n", "problem", "n", "Hessian", "iterations", "gradients", "products B p", "seconds");
        for (const Problem& p : problems)
            for (int k = identity; k < 4; ++k) {
                SparseMinimizeOptions opt;
                opt.hessian = SparseHessian(k);
                opt.start_from_differences = !identity;
                const double t = now();
                const auto r = minimize_sparse(p.f, p.pattern, p.x0, opt);
                std::printf("   %-30s %6zu  %-30s %9d%s %10lld %14lld %9.3f\n", k == identity ? p.name.c_str() : "",
                            p.x0.size(), names[k], r.iterations, norm(r.g) < 1e-3 ? " " : "*", (long long)r.evaluations, (long long)r.products,
                            now() - t);
                std::fflush(stdout);
            }
    }
}

SparseMatrix random_symmetric(const SparseMatrix& pattern, std::mt19937& g) {
    std::normal_distribution<double> normal;
    SparseMatrix B = pattern;
    for (std::size_t i = 0; i < B.rows; ++i)
        for (std::size_t q = B.row_ptr[i]; q < B.row_ptr[i + 1]; ++q) {
            const std::size_t j = B.col[q];
            if (j < i) continue;
            B.val[q] = normal(g);
            for (std::size_t r = B.row_ptr[j]; r < B.row_ptr[j + 1]; ++r) if (B.col[r] == i) B.val[r] = B.val[q];
        }
    return B;
}

void cost() {
    std::printf("\n2. Time of one update (ms), random data, best of 5\n\n   %-28s %8s %12s %14s %12s\n", "pattern", "n", "explicit", "least change", "ratio");
    std::mt19937 g(3);
    std::normal_distribution<double> normal;
    for (int k = 0; k < 4; ++k) {
        const SparseMatrix pattern = k == 0 ? band(10000, 1) : k == 1 ? band(10000, 10) : k == 2 ? grid(100) : grid(300);
        const SparseMatrix B = random_symmetric(pattern, g);
        Vector d(B.rows), y(B.rows);
        for (double& t : d) t = normal(g);
        for (double& t : y) t = normal(g);
        double a = 1e9, b = 1e9;
        for (int i = 0; i < 5; ++i) {
            double t = now();
            symmetric_secant_update(B, d, y);
            a = std::min(a, now() - t), t = now();
            least_change_secant_update(B, d, y);
            b = std::min(b, now() - t);
        }
        std::printf("   %-28s %8zu %12.2f %14.2f %12.1f\n", k == 0 ? "tridiagonal" : k == 1 ? "21 diagonals" : "grid, 5 points", B.rows, 1e3 * a, 1e3 * b, b / a);
    }
}

void definite() {
    std::printf("\n3. Positive definite updates: largest element of the new matrix / largest of the old one and of H.\n"
                "   Tridiagonal, y = H d with H definite and random, 200 cases per row\n\n");
    std::printf("   %4s | %-44s | %-44s\n   %4s | %10s %12s %20s | %10s %12s %20s\n", "", "section 4 of the paper (min_pivot 0.1)",
                "explicit formula + make_definite", "n", "median", "largest", "definite", "median", "largest", "definite");
    std::mt19937 g(4);
    std::normal_distribution<double> normal;
    const auto largest = [](const SparseMatrix& M) {
        double s = 0;
        for (double t : M.val) s = std::max(s, std::fabs(t));
        return s;
    };
    for (std::size_t n : {5, 10, 20, 40}) {
        std::vector<double> growth[2];
        int good[2] = {0, 0};
        for (int k = 0; k < 200; ++k) {
            // H = C C^T with C bidiagonal; the old matrix is another one like it.
            const auto positive = [&] {
                Triplets t;
                Vector a(n), b(n);
                for (std::size_t i = 0; i < n; ++i) a[i] = normal(g), b[i] = normal(g);
                for (std::size_t i = 0; i < n; ++i) {
                    t.emplace_back(i, i, a[i] * a[i] + (i ? b[i] * b[i] : 0) + 0.1);
                    if (i) t.emplace_back(i, i - 1, b[i] * a[i - 1]), t.emplace_back(i - 1, i, b[i] * a[i - 1]);
                }
                return SparseMatrix::from_triplets(n, n, t);
            };
            const SparseMatrix H = positive(), B = positive();
            Vector d(n);
            for (double& t : d) t = normal(g);
            const Vector y = matvec(H, d);
            const double size = std::max(largest(H), largest(B));
            SecantOptions opt;
            opt.quasi_definite = true, opt.order = SecantOrder::Tree;
            const SecantResult paper = symmetric_secant_update(B, d, y, opt);
            growth[0].push_back(largest(paper.B) / size);
            good[0] += is_positive_definite(paper.B);
            SparseMatrix ours = symmetric_secant_update(B, d, y).B;
            good[1] += make_definite(ours, d);
            growth[1].push_back(largest(ours) / size);
        }
        std::printf("   %4zu |", n);
        for (int q = 0; q < 2; ++q) {
            std::sort(growth[q].begin(), growth[q].end());
            std::printf(" %10.1e %12.1e %16d/200%s", growth[q][100], growth[q].back(), good[q], q ? "\n" : " |");
        }
    }
}

}  // namespace

int main() {
    minimise();
    cost();
    definite();
}

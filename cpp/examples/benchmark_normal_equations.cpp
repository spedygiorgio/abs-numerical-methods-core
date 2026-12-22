// benchmark_normal_equations.cpp - the experiments of Spedicato & Bonomi (2007),
// "Application of ABS methods to the primal-dual interior point method for linear programming",
// repeated with normal_equations.hpp, plus two experiments of our own.
//
//   Tables 1-3   same matrices as the paper, n = 200, exact solution x = (1,...,1), b = A A^T x.
//   Table 4      interior-point-like scaling A = B S: which second stage is reliable?
//   Table 5      time.
//
// METHODS
//   direct Huang   modified Huang on the matrix A A^T        (columns E1, R1 of the paper)
//   Cholesky       the standard choice in interior point codes, on A A^T
//   ABS paper      extended system, Huang in both stages      (columns E2, R2 of the paper)
//   ABS reuse      extended system, second stage L^T x = t    (our default)
//
// WHICH RESIDUAL?  The paper does not say how R2 is measured, so we print the three candidates:
//   normal    || A (A^T x) - b ||     the residual of the problem we want to solve
//   stage 1   || A y - b ||
//   stage 2   || A^T x - y ||
// They are computed in long double so that the measurement adds no error of its own.
#include <chrono>
#include <cstdio>
#include <random>

#include "absla/absla.hpp"
using namespace absla;
using Long = long double;

// A^T x (transposed = true) or A x, accumulated in long double.
template <class V>
static std::vector<Long> mul(const Matrix& A, const V& x, bool transposed) {
    std::vector<Long> y(transposed ? A.cols : A.rows, 0.0L);
    for (std::size_t i = 0; i < A.rows; ++i)
        for (std::size_t j = 0; j < A.cols; ++j)
            if (transposed) y[j] += (Long)A(i, j) * x[i];
            else y[i] += (Long)A(i, j) * x[j];
    return y;
}
template <class U, class V>
static double distance(const U& a, const V& b) {
    Long s = 0;
    for (std::size_t i = 0; i < a.size(); ++i) s += ((Long)a[i] - b[i]) * ((Long)a[i] - b[i]);
    return (double)std::sqrt(s);
}
static double normal_residual(const Matrix& A, const Vector& x, const Vector& b) {
    return distance(mul(A, mul(A, x, true), false), b);
}

// Cholesky factorisation of M and solution of M x = b.  Returns false on breakdown (pivot <= 0).
static bool cholesky(Matrix M, Vector b, Vector& x) {
    const std::size_t m = M.rows;
    for (std::size_t i = 0; i < m; ++i)
        for (std::size_t j = 0; j <= i; ++j) {
            const double v = M(i, j) - dot(M.row(i), M.row(j), j);
            if (i == j) {
                if (!(v > 0)) return false;
                M(i, i) = std::sqrt(v);
            } else M(i, j) = v / M(j, j);
        }
    for (std::size_t i = 0; i < m; ++i) b[i] = (b[i] - dot(M.row(i), b.data(), i)) / M(i, i);
    for (std::size_t i = m; i-- > 0;) {
        b[i] /= M(i, i);
        for (std::size_t j = 0; j < i; ++j) b[j] -= M(i, j) * b[i];
    }
    x = b;
    return true;
}
static Matrix gram(const Matrix& A) {                       // A A^T in double, as a user would do
    Matrix M(A.rows, A.rows);
    for (std::size_t i = 0; i < A.rows; ++i)
        for (std::size_t j = 0; j <= i; ++j) M(i, j) = M(j, i) = dot(A.row(i), A.row(j), A.cols);
    return M;
}
static Vector rhs_for_ones(const Matrix& A) {               // b = A A^T (1,...,1), rounded once
    const auto l = mul(A, mul(A, Vector(A.rows, 1.0), true), false);
    return Vector(l.begin(), l.end());
}

static void header() {
    std::printf("%6s  %-13s %6s %10s %12s %12s %12s %12s\n", "m", "method", "rank", "error", "normal res",
                "normal/||b||", "stage 1 res", "stage 2 res");
}
static void line(std::size_t m, const char* name, std::size_t rank, const Matrix& A, const Vector& b, const Vector& x,
                 const Vector* y) {
    const double r = normal_residual(A, x, b);
    std::printf("%6zu  %-13s %6zu %10.1e %12.1e %12.1e ", m, name, rank, distance(x, Vector(m, 1.0)), r, r / norm(b));
    if (y) std::printf("%12.1e %12.1e\n", distance(mul(A, *y, false), b), distance(mul(A, x, true), *y));
    else std::printf("%12s %12s\n", "-", "-");
}
static void compare(const Matrix& A) {
    const std::size_t m = A.rows;
    const Vector b = rhs_for_ones(A);
    const Matrix M = gram(A);
    // "Direct" Huang without a compatibility stop: rows judged redundant are just skipped, as in the paper.
    Options o;
    o.dep_tol = auto_tol;
    o.res_tol = 1e300;
    const Result h = solve(M, b, Method::ModifiedHuang, o);
    line(m, "direct Huang", h.rank, A, b, h.x, nullptr);
    Vector x;
    if (cholesky(M, b, x)) line(m, "Cholesky", m, A, b, x, nullptr);
    else std::printf("%6zu  %-13s breakdown (pivot <= 0)\n", m, "Cholesky");
    NormalEquationsOptions paper;
    paper.second_stage = SecondStage::Huang;
    const auto p = solve_normal_second_kind(A, b, paper), r = solve_normal_second_kind(A, b);
    line(m, "ABS paper", p.rank, A, b, p.x, &p.y);
    line(m, "ABS reuse", r.rank, A, b, r.x, &r.y);
    std::printf("        ||b|| = %.1e, so storing b in double already costs up to %.1e\n", norm(b), 1.1e-16 * norm(b));
}

// First m rows of the Householder matrix I - 2 u u^T, u = (1,...,1)/sqrt(n) (the paper does not give u),
// with columns scaled alternately by 10^k and 10^-k.
static Matrix scaled_householder(std::size_t m, std::size_t n, double k) {
    Matrix A(m, n);
    for (std::size_t i = 0; i < m; ++i)
        for (std::size_t j = 0; j < n; ++j)
            A(i, j) = ((i == j) - 2.0 / n) * std::pow(10.0, j % 2 ? -k : k);
    return A;
}

int main() {
    const std::size_t n = 200, ms[] = {2, n / 4, n / 2, 3 * n / 4, n - 2};
    std::printf("TABLE 1: Micchelli matrix a_ij = |i-j|, first m rows, n = %zu\n", n);
    header();
    for (std::size_t m : ms) {
        Matrix A(m, n);
        for (std::size_t i = 0; i < m; ++i)
            for (std::size_t j = 0; j < n; ++j) A(i, j) = std::fabs((double)i - (double)j);
        compare(A);
    }
    for (int k : {1, 5}) {
        std::printf("\nTABLE %d: Householder matrix, columns scaled by 10^%d, 10^-%d, n = %zu\n", k == 1 ? 2 : 3, k, k, n);
        header();
        for (std::size_t m : ms) compare(scaled_householder(m, n, k));
    }

    // Our experiment: random B (60 x 150) and scalings like the late iterations of an interior point
    // method.  Relative normal residual of the possible solvers, WORST of 21 random scalings.
    //   4a  s_j log-uniform in [10^-k, 10^k]
    //   4b  only 40 < m columns are large (10^k) and the other 110 are small (10^-k): what happens at a
    //       degenerate vertex of the LP.  Then cond(A) is about 10^2k and cond(A A^T) about 10^4k.
    std::mt19937 g(1);
    std::uniform_real_distribution<double> U(-1, 1);
    Matrix B(60, 150);
    for (double& v : B.data) v = U(g);
    ScaledNormalEquations seq(B);
    for (int degenerate = 0; degenerate < 2; ++degenerate) {
        std::printf("\nTABLE 4%c: B random 60 x 150, %s:\n         worst ||A A^T x - b|| / ||b|| over 21 scalings  (worst error in x)\n",
                    degenerate ? 'b' : 'a', degenerate ? "40 columns scaled by 10^k and 110 by 10^-k" : "s_j log-uniform in [10^-k, 10^k]");
        std::printf("%4s %22s %22s %22s %22s %22s\n", "k", "Cholesky", "ABS paper", "ABS fixed basis", "ABS reuse", "reuse, dep_tol 1e-6");
        for (int k : {0, 1, 2, 3, 4, 5, 6, 8}) {
            std::vector<double> res[5], err[5];
            int breakdowns = 0;
            for (int rep = 0; rep < 21; ++rep) {
                Vector s(B.cols);
                for (double& v : s) v = std::pow(10.0, k * U(g));
                if (degenerate) {
                    for (std::size_t j = 0; j < s.size(); ++j) s[j] = std::pow(10.0, j < 40 ? k : -k);
                    std::shuffle(s.begin(), s.end(), g);
                }
                Matrix A = B;
                for (std::size_t i = 0; i < A.rows; ++i)
                    for (std::size_t j = 0; j < A.cols; ++j) A(i, j) *= s[j];
                const Vector b = rhs_for_ones(A), ones(B.rows, 1.0);
                auto add = [&](int which, const Vector& x) {
                    res[which].push_back(normal_residual(A, x, b) / norm(b));
                    err[which].push_back(distance(x, ones) / norm(ones));
                };
                Vector x;
                if (cholesky(gram(A), b, x)) add(0, x);
                else ++breakdowns;
                NormalEquationsOptions paper;
                paper.second_stage = SecondStage::Huang;
                add(1, solve_normal_second_kind(A, b, paper).x);
                add(2, seq.solve_fixed_basis(s, b).x);
                add(3, seq.solve(s, b).x);
                NormalEquationsOptions loose;            // drop the nearly redundant rows (regularisation)
                loose.dep_tol = 1e-6;
                add(4, solve_normal_second_kind(A, b, loose).x);
            }
            auto worst = [](const std::vector<double>& v) { return *std::max_element(v.begin(), v.end()); };
            std::printf("%4d", k);
            for (int w = 0; w < 5; ++w) {
                if (res[w].empty()) std::printf(" %22s", "always breaks down");
                else std::printf("     %8.1e (%7.1e)", worst(res[w]), worst(err[w]));
            }
            if (breakdowns) std::printf("   Cholesky broke down %d/21", breakdowns);
            std::printf("\n");
        }
    }

    std::printf("\nTABLE 5: time in ms, random A (best of 3)\n%12s %12s %12s %12s\n", "m x n", "Cholesky", "ABS paper",
                "ABS reuse");
    for (auto [m, nn] : {std::pair<std::size_t, std::size_t>{100, 300}, {200, 600}, {400, 1200}}) {
        Matrix A(m, nn);
        for (double& v : A.data) v = U(g);
        const Vector b = rhs_for_ones(A);
        auto best = [](auto&& f) {
            double t = 1e300;
            for (int i = 0; i < 3; ++i) {
                const auto t0 = std::chrono::steady_clock::now();
                f();
                t = std::min(t, std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count());
            }
            return t;
        };
        NormalEquationsOptions paper;
        paper.second_stage = SecondStage::Huang;
        Vector x;
        const double t0 = best([&] { cholesky(gram(A), b, x); }), t1 = best([&] { x = solve_normal_second_kind(A, b, paper).x; }),
                     t2 = best([&] { x = solve_normal_second_kind(A, b).x; });
        std::printf("%5zu x %-5zu %11.1f %12.1f %12.1f\n", m, nn, t0, t1, t2);
    }
}

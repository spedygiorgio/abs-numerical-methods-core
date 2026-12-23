// benchmark_refinement.cpp - what was taken from the original Bergamo codes (docs/ITERATIVE_REFINEMENT.md):
//   1. iterative refinement (iterative_refinement.hpp): error against cond(A), with LAPACK dgesv and dsgesv (factors
//      in float, residual in double: the modern relative of Abspack1), and dgels for least squares;
//   2. the two forms of implicit QR;
//   3. least squares of deficient rank;
//   4. the four methods for KKT systems;
//   5. conjugate gradients and Craig with limited re-orthogonalisation;
//   6. times;
//   7. refinement with GMRES (factors in float) against new factors in double.
// The reference solutions are obtained by refinement with factors in double, checked in tests/ against integer
// problems with a known solution; for this reason section 1 goes up to cond(A) = 1e14 only.
#include <array>
#include <chrono>
#include <cstdio>

#include "absla/absla.hpp"
#include "abspack.h"
#include "../tests/testing.hpp"
#ifdef HAVE_LAPACKE
#include <lapacke.h>
#endif
using namespace absla;

static Matrix with_singular_values(std::size_t m, std::size_t n, std::size_t rank, double cond, unsigned seed, Matrix* right = nullptr) {
    const std::size_t k = std::min(m, n);
    const Matrix U = MgsFactorization(testing::random_matrix(m, k, seed)).Q, W = MgsFactorization(testing::random_matrix(n, k, seed + 1)).Q;
    Matrix A(m, n);
    for (std::size_t t = 0; t < rank; ++t) {
        const double s = std::pow(cond, -(double)t / (rank - 1));
        for (std::size_t i = 0; i < m; ++i)
            for (std::size_t j = 0; j < n; ++j) A(i, j) += U(i, t) * s * W(j, t);
    }
    if (right) *right = W;
    return A;
}
static double error(const Vector& x, const Vector& y) {
    Vector d = x;
    for (std::size_t i = 0; i < y.size(); ++i) d[i] -= y[i];
    return norm(d) / norm(y);
}
static double median(Vector v) {
    std::sort(v.begin(), v.end());
    return v[v.size() / 2];
}
template <class F>
static double seconds(F&& f) {
    const auto t0 = std::chrono::steady_clock::now();
    f();
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
}
static const int kRuns = 11;

static void refinement() {
    std::printf("1. RELATIVE ERROR of x, median of %d random matrices\n", kRuns);
    for (int kind = 0; kind < 3; ++kind) {
        const std::size_t m = kind == 1 ? 120 : 60, n = kind == 2 ? 120 : 60;
        std::printf("\n   %s, %zu x %zu\n", kind == 0 ? "square systems" : kind == 1 ? "least squares, large residual" : "minimum norm", m, n);
        std::printf("   %-6s %11s %11s %13s %13s %8s %8s\n", "cond", "ABS", kind ? "dgels" : "dgesv", kind ? "" : "dsgesv", "ABS refined", "steps", "factors");
        for (double cond : {1e2, 1e4, 1e6, 1e8, 1e10, 1e12, 1e14}) {
            Vector plain, lapack, mixed, refined, steps;
            int with_float = 0;
            for (int run = 0; run < kRuns; ++run) {
                const Matrix A = with_singular_values(m, n, std::min(m, n), cond, 1000 * kind + 10 * run + 1);
                Vector b = matvec(A, testing::random_vector(n, run + 5));
                if (kind == 1) {
                    const Vector e = testing::random_vector(m, run + 77);
                    for (std::size_t i = 0; i < m; ++i) b[i] += 0.1 * e[i];
                }
                RefinedOptions o;
                o.factors = FactorPrecision::Double;
                const Vector x = kind == 0 ? solve_refined(A, b, o).x : least_squares_refined(A, b, o).x;
                const RefinedResult r = kind == 0 ? solve_refined(A, b) : least_squares_refined(A, b);
                ImplicitOptions lx;
                lx.dep_tol = auto_tol;
                plain.push_back(error(kind == 0 ? solve_implicit(A, b, lx).x : least_squares_min_norm(A, b, auto_tol).x, x));
                refined.push_back(error(r.x, x));
                steps.push_back((double)r.iterations);
                with_float += r.factors == FactorPrecision::Single;
#ifdef HAVE_LAPACKE
                Vector a = A.data, c = b, y(std::max(m, n));
                if (kind == 0) {
                    std::vector<lapack_int> p(n);
                    lapack_int it;
                    LAPACKE_dgesv(LAPACK_ROW_MAJOR, n, 1, a.data(), n, p.data(), c.data(), 1);
                    lapack.push_back(error(c, x));
                    a = A.data, c = b;
                    LAPACKE_dsgesv(LAPACK_ROW_MAJOR, n, 1, a.data(), n, p.data(), c.data(), 1, y.data(), 1, &it);
                    mixed.push_back(error(y, x));
                } else {
                    c.resize(std::max(m, n));
                    LAPACKE_dgels(LAPACK_ROW_MAJOR, 'N', m, n, 1, a.data(), n, c.data(), 1);
                    lapack.push_back(error(Vector(c.begin(), c.begin() + n), x));
                }
#endif
            }
            std::printf("   %-6.0e %11.1e %11.1e ", cond, median(plain), lapack.empty() ? NAN : median(lapack));
            if (mixed.empty()) std::printf("%13s", ""); else std::printf("%13.1e", median(mixed));
            std::printf(" %13.1e %8.0f %s\n", median(refined), median(steps), with_float == kRuns ? "   float" : with_float ? "   mixed" : "  double");
        }
    }
}

static void implicit_qr_forms() {
    std::printf("\n2. IMPLICIT QR, 60 x 20, b in the range of A: relative error, median of %d\n", kRuns);
    std::printf("   %-6s %13s %13s %13s\n", "cond", "v = A p", "Gram-Schmidt", "dgels");
    for (double cond : {1e4, 1e8, 1e12, 1e14}) {
        Vector e[3];
        for (int run = 0; run < kRuns; ++run) {
            const Matrix A = with_singular_values(60, 20, 20, cond, 10 * run + 3);
            const Vector x = testing::random_vector(20, run + 5), b = matvec(A, x);
            for (int form = 0; form < 2; ++form) {
                ImplicitQrOptions o;
                o.dep_tol = 0;
                o.gram_schmidt = form == 1;
                e[form].push_back(error(implicit_qr_least_squares(A, b, o).x, x));
            }
#ifdef HAVE_LAPACKE
            Vector a = A.data, c = b;
            LAPACKE_dgels(LAPACK_ROW_MAJOR, 'N', 60, 20, 1, a.data(), 20, c.data(), 1);
            c.resize(20);
            e[2].push_back(error(c, x));
#endif
        }
        std::printf("   %-6.0e %13.1e %13.1e %13.1e\n", cond, median(e[0]), median(e[1]), e[2].empty() ? NAN : median(e[2]));
    }
}

static void deficient_rank() {
    std::printf("\n3. DEFICIENT RANK, minimum-norm solution: relative error, median of %d (cond of the nonzero part)\n", kRuns);
    std::printf("   %-14s %-6s %12s %12s %12s %12s %12s\n", "m x n, rank", "cond", "Alg. 1", "min_norm", "implicit QR", "implicit LX", "dgelsd");
    for (auto [m, n, r] : {std::array<std::size_t, 3>{100, 40, 30}, {100, 90, 80}, {40, 100, 30}})
        for (double cond : {1e2, 1e6, 1e10}) {
            Vector e[5];
            for (int run = 0; run < kRuns; ++run) {
                Matrix W;
                const Matrix A = with_singular_values(m, n, r, cond, 10 * run + 4, &W);
                const Vector z = testing::random_vector(n, run + 5), b = matvec(A, z);
                Vector x(n, 0.0);                              // projection of z on the row space
                for (std::size_t t = 0; t < r; ++t) {
                    double c = 0;
                    for (std::size_t j = 0; j < n; ++j) c += W(j, t) * z[j];
                    for (std::size_t j = 0; j < n; ++j) x[j] += c * W(j, t);
                }
                ImplicitQrOptions o;
                o.min_norm = o.gram_schmidt = o.reproject_scaling = true;
                e[0].push_back(error(least_squares_extended_system(A, b, 1e-12).x, x));
                e[1].push_back(error(least_squares_min_norm(A, b, 1e-12).x, x));
                e[2].push_back(error(implicit_qr_least_squares(A, b, o).x, x));
                e[3].push_back(error(implicit_lx_least_squares(A, b, 1e-12).x, x));
#ifdef HAVE_LAPACKE
                Vector a = A.data, c = b, s(std::min(m, n));
                c.resize(std::max(m, n));
                lapack_int rank;
                LAPACKE_dgelsd(LAPACK_ROW_MAJOR, m, n, 1, a.data(), n, c.data(), 1, s.data(), 1e-13, &rank);
                c.resize(n);
                e[4].push_back(error(c, x));
#endif
            }
            char size[80];
            std::snprintf(size, sizeof size, "%zux%zu, %zu", m, n, r);
            std::printf("   %-14s %-6.0e", size, cond);
            for (const Vector& v : e) std::printf(" %12.1e", v.empty() ? NAN : median(v));
            std::printf("\n");
        }
}

static void kkt() {
    std::printf("\n4. KKT SYSTEMS, n unknowns, k constraints, G positive definite: relative error of p (median of %d) and seconds\n", kRuns);
    std::printf("   %-10s %-6s %18s %18s %18s %18s\n", "n, k", "cond G", "full", "null space", "one-sided", "modified Huang");
    using Solver = KktResult (*)(const Matrix&, const Vector&, const Matrix&, const Vector&);
    const Solver solvers[] = {solve_kkt_full, solve_kkt_null_space, solve_kkt_one_sided, solve_kkt_huang};
    for (auto [n, k] : {std::array<std::size_t, 2>{100, 20}, {100, 80}})
        for (double cond : {1e2, 1e8}) {
            Vector e[4], t[4];
            for (int run = 0; run < kRuns; ++run) {
                const Matrix B = with_singular_values(n, n, n, std::sqrt(cond), 10 * run + 6);
                const Matrix G = matmul(transpose(B), B), C = testing::random_matrix(k, n, run + 60);
                const Vector g = testing::random_vector(n, run + 61), c = testing::random_vector(k, run + 62);
                Matrix K(n + k, n + k);
                Vector rhs = g;
                rhs.insert(rhs.end(), c.begin(), c.end());
                for (std::size_t i = 0; i < n; ++i) {
                    for (std::size_t j = 0; j < n; ++j) K(i, j) = G(i, j);
                    for (std::size_t j = 0; j < k; ++j) K(i, n + j) = K(n + j, i) = C(j, i);
                }
                Vector x = solve_refined(K, rhs).x;            // the reference
                x.resize(n);
                for (int s = 0; s < 4; ++s) {
                    KktResult r;
                    t[s].push_back(seconds([&] { r = solvers[s](G, g, C, c); }));
                    e[s].push_back(error(r.p, x));
                }
            }
            char size[80];
            std::snprintf(size, sizeof size, "%zu, %zu", n, k);
            std::printf("   %-10s %-6.0e", size, cond);
            for (int s = 0; s < 4; ++s) std::printf("   %.1e %6.4fs", median(e[s]), median(t[s]));
            std::printf("\n");
        }
}

static void reorthogonalisation() {
    std::printf("\n5. LIMITED RE-ORTHOGONALISATION of residuals and directions, n = 200, tol 1e-10, at most 4000 steps\n");
    const std::size_t n = 200;
    for (int method = 0; method < 2; ++method) {
        const double cond = method == 0 ? 1e6 : 1e3;           // Craig works on A A^T
        const Matrix U = MgsFactorization(testing::random_matrix(n, n, 21)).Q;
        Matrix A(n, n);
        for (std::size_t t = 0; t < n; ++t)
            for (std::size_t i = 0; i < n; ++i)
                for (std::size_t j = 0; j < n; ++j) A(i, j) += U(i, t) * std::pow(cond, -(double)t / (n - 1)) * U(j, t);
        const Vector x = testing::random_vector(n, 22), b = matvec(A, x);
        std::printf("   %s, cond(A) = %.0e\n", method == 0 ? "conjugate gradients" : "Craig", cond);
        std::printf("   %-32s %6s %12s %10s %10s\n", "", "steps", "error", "seconds", "memory");
        for (std::size_t limit : {std::size_t(1), std::size_t(20), std::size_t(100), std::size_t(150), std::size_t(0)})
            for (bool first : {false, true}) {
                if (first && limit <= 1) continue;
                IterativeOptions o;
                o.tol = 1e-10, o.max_iter = 4000;
                if (limit != 1) o.reorthogonalize = o.reorthogonalize_directions = true;   // 1: the plain method
                o.reorth_vectors = limit, o.reorth_first = first;
                const IterativeResult r = method == 0 ? cg(A, b, o) : craig(A, b, o);
                std::printf("   %-32s %6zu %12.1e %10.4f %10zu%s\n", r.method.c_str(), r.iterations, error(r.x, x), r.seconds, r.memory_doubles,
                            r.converged ? "" : "  not converged");
            }
    }
}

static void times() {
    std::printf("\n6. SECONDS, random matrices, one right-hand side\n");
    std::printf("   header-only C++ (no BLAS)      n x n: %-12s %-14s 2n x n: %-12s %-12s %-12s\n", "implicit LX", "refined", "min_norm", "implicit LX", "refined");
    for (std::size_t n : {200, 400}) {
        const Matrix A = testing::random_matrix(n, n, 31), T = testing::random_matrix(2 * n, n, 32);
        const Vector b = testing::random_vector(n, 33), c = testing::random_vector(2 * n, 34);
        std::printf("   n = %-34zu %-12.4f %-14.4f         %-12.4f %-12.4f %-12.4f\n", n, seconds([&] { solve_lx(A, b); }),
                    seconds([&] { solve_refined(A, b); }), seconds([&] { least_squares_min_norm(T, c); }),
                    seconds([&] { implicit_lx_least_squares(T, c); }), seconds([&] { least_squares_refined(T, c); }));
    }
    std::printf("   compiled library (%s)  2n x n: %-12s %-14s\n", absp_blas(), "absp_dlstsq", "absp_dlstsq_refined");
    for (std::size_t n : {500, 1000}) {
        const Matrix T = testing::random_matrix(n, 2 * n, 35);     // by columns: 2n x n
        const Vector c = testing::random_vector(2 * n, 36);
        Vector x(n);
        const absp_int M = (absp_int)(2 * n), N = (absp_int)n;
        std::printf("   n = %-41zu %-12.4f %-14.4f\n", n, seconds([&] { absp_dlstsq(M, N, 1, T.data.data(), M, c.data(), M, -1, x.data(), N, nullptr); }),
                    seconds([&] { absp_dlstsq_refined(M, N, 1, T.data.data(), M, c.data(), M, -1, x.data(), N, nullptr, nullptr); }));
    }
}

// Square matrix with singular values s(0) .. s(n-1).
template <class S>
static Matrix with_spectrum(std::size_t n, unsigned seed, S&& s) {
    const Matrix U = MgsFactorization(testing::random_matrix(n, n, seed)).Q, W = MgsFactorization(testing::random_matrix(n, n, seed + 1)).Q;
    Matrix A(n, n);
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t t = 0; t < n; ++t) {
            const double u = U(i, t) * s(t);
            for (std::size_t j = 0; j < n; ++j) A(i, j) += u * W(j, t);
        }
    return A;
}

static void gmres_refinement() {
    std::printf("\n7. REFINEMENT WITH GMRES: ms, best of 3 (iterations of GMRES; - = no convergence)\n");
    for (std::size_t n : {200, 400, 800}) {
        std::printf("\n   n = %zu\n   %-28s %-6s %12s %18s %18s %14s %12s\n", n, "singular values", "cond", "float only", "GMRES, no limit",
                    "default", "without GMRES", "double only");
        for (int kind = 0; kind < 3; ++kind)
            for (double cond : {1e4, 1e6, 1e7, 1e8, 1e10, 1e12}) {
                const double last = double(n - 1);
                const Matrix A = with_spectrum(n, 5, [&](std::size_t t) {
                    return kind == 0 ? (t + 1 == n ? 1 / cond : 1.0) : kind == 1 ? 1 - (1 - 1 / cond) * double(t) / last : std::pow(cond, -double(t) / last);
                });
                const Vector b = testing::random_vector(n, 9);
                std::printf("   %-28s %-6.0e", kind == 0 ? "one small, the others 1" : kind == 1 ? "arithmetic progression" : "geometric progression", cond);
                for (int variant = 0; variant < 5; ++variant) {
                    RefinedOptions o;
                    if (variant < 2) o.fallback = false;
                    if (variant == 0 || variant == 3) o.gmres_iterations = 0;
                    if (variant == 1) o.gmres_iterations = 20 * n;
                    if (variant == 4) o.factors = FactorPrecision::Double;
                    RefinedResult r;
                    double t = INFINITY;
                    for (int run = 0; run < (variant == 1 ? 1 : 3); ++run) t = std::min(t, 1e3 * seconds([&] { r = solve_refined(A, b, o); }));
                    char text[40];
                    if (!r.converged) std::snprintf(text, sizeof text, "-");
                    else if (variant == 1 || variant == 2) std::snprintf(text, sizeof text, "%.1f (%zu)", t, r.gmres_iterations);
                    else std::snprintf(text, sizeof text, "%.1f", t);
                    std::printf(" %*s", variant == 0 || variant == 4 ? 12 : variant == 3 ? 14 : 18, text);
                }
                std::printf("\n");
            }
    }
}

int main(int argc, char** argv) {
    if (argc > 1 && std::string(argv[1]) == "gmres") {      // section 7 alone
        gmres_refinement();
        return 0;
    }
    refinement();
    implicit_qr_forms();
    deficient_rank();
    kkt();
    reorthogonalisation();
    times();
    gmres_refinement();
    return 0;
}

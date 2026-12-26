// benchmark_reprojection.cpp - when is it worth projecting the search direction a second time?
//
// Three ways to compute p_i = H_i^T z_i in the conjugate direction methods (v_i = p_i):
//   once      one product
//   adaptive  a second product only where the first one removed much ("twice is enough": Abaffy 2016 and 2017,
//             Abaffy and Moriggia 2024; Options::reproject_kappa)
//   always    two products at every step (Options::reprojections = 1)
//
//   Part 1  the experiment of Abaffy (2017): how well conjugate are the directions, for several choices of z_i and w_i
//   Part 2  the iterative methods ABS-CG, ABS-GMRES, ABS-LSQR and ABS-Craig: products, iterations, error and time
//   Part 3  ABS-Craig on 360 systems, against Craig's method with full re-orthogonalisation
// The results are discussed in docs/REPROJECTION.md.
#include <algorithm>
#include <cstdio>
#include <string>

#include "absla/absla.hpp"
#include "../tests/testing.hpp"

using namespace absla;

namespace {
// max over i != j of |p_i^T A p_j| / (||p_i||_A ||p_j||_A): 0 for exactly conjugate directions, 1 for parallel ones.
// Computed in long double, so that on ill-conditioned matrices the measure itself is not the largest error.
double conjugacy(const Matrix& A, const std::vector<Vector>& P) {
    const std::size_t n = A.rows, k = P.size();
    std::vector<std::vector<long double>> AP(k, std::vector<long double>(n, 0.0L));
    for (std::size_t j = 0; j < k; ++j)
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t c = 0; c < n; ++c) AP[j][i] += static_cast<long double>(A(i, c)) * P[j][c];
    const auto product = [&](std::size_t i, std::size_t j) {
        long double s = 0.0L;
        for (std::size_t c = 0; c < n; ++c) s += P[i][c] * AP[j][c];
        return s;
    };
    std::vector<long double> d(k);
    for (std::size_t i = 0; i < k; ++i) d[i] = std::sqrt(std::fabs(product(i, i)));
    long double worst = 0.0L;
    for (std::size_t i = 0; i < k; ++i)
        for (std::size_t j = 0; j < i; ++j) worst = std::max(worst, std::fabs(product(i, j)) / (d[i] * d[j]));
    return static_cast<double>(worst);
}

struct Variant { const char* name; ParamFn z, w; };   // w empty: w_i = z_i, that is formula (8.24) of the 1989 book

std::vector<Variant> variants() {
    const ParamFn r = [](const State& s) { return s.r; };
    const ParamFn a = [](const State& s) { return Vector(s.A.row(s.i), s.A.row(s.i) + s.A.cols); };
    const ParamFn e = [](const State& s) { return unit(s.A.cols, s.i); };
    const ParamFn Ap = [](const State& s) { return matTvec(s.A, s.p); };     // then H is a symmetric matrix
    return {{"z = r, w = z   (S2rr, S2rp824)", r, {}}, {"z = r, w = A p (S2rsz, S2HSsz)", r, Ap}, {"z = r, w = a   (S2ra)", r, a},
            {"z = r, w = e   (S2re)", r, e},           {"z = a, w = z   (S2aa, S2ap824)", a, {}}, {"z = a, w = A p (S2a, S2asz)", a, Ap},
            {"z = a, w = e   (S2ae)", a, e},           {"z = e, w = z   (S2ee, S2ep824)", e, {}}, {"z = e, w = A p (S2esz, S2LU)", e, Ap},
            {"z = e, w = a   (S2ea)", e, a}};
}

void directions(const char* title, const Matrix& A) {
    const std::size_t n = A.rows;
    const Vector b = matvec(A, testing::random_vector(n, 5));
    std::printf("\n%s\n  %-32s %-21s %-27s %-27s %-21s\n", title, "", "once", "adaptive, kappa = 1.25", "adaptive, kappa = 100", "always");
    std::printf("  %-32s %-21s %-27s %-27s %-21s\n", "", "conjug.  resid. steps", "conjug.  resid. steps  rep.", "conjug.  resid. steps  rep.", "conjug.  resid. steps");
    for (const Variant& t : variants()) {
        Parameters prm;
        prm.v_depends_on_p = true;
        prm.v = [](const State& s) { return s.p; };
        prm.z = t.z, prm.w = t.w;
        std::printf("  %-32s", t.name);
        for (int mode = 0; mode < 4; ++mode) {
            Options o;
            o.dep_tol = 1e-15;
            o.reproject_kappa = mode == 1 ? 1.25 : mode == 2 ? 100.0 : 0.0;
            o.reprojections = mode == 3;
            const GenericResult g = solve_generic(A, b, prm, o);
            std::printf(" %.1e %.1e %4zu", conjugacy(A, g.P), residual_norm(A, g.x, b) / norm(b), g.rank);
            if (mode == 1 || mode == 2) std::printf(" %5zu", g.reprojected);
        }
        std::printf("\n");
    }
}

template <class Op, class Method>
void iterate(const char* title, const Op& A, double tol, std::size_t max_iter, const Method& method) {
    const Vector xs = testing::random_vector(A.cols, 7), b = matvec(A, xs);
    std::printf("\n%s, n = %zu, tol = %.0e\n", title, A.cols, tol);
    for (int mode = 0; mode < 5; ++mode) {
        IterativeOptions o;
        o.tol = tol, o.max_iter = max_iter;
        o.reproject_kappa = mode == 1 ? 1.25 : mode == 2 ? 10.0 : mode == 3 ? 100.0 : 0.0;
        o.reprojections = mode == 4;
        IterativeResult r = method(A, b, o);
        for (int k = 0; k < 2; ++k) r.seconds = std::min(r.seconds, method(A, b, o).seconds);
        Vector e = r.x, d = matvec(A, r.x);
        for (std::size_t i = 0; i < e.size(); ++i) e[i] -= xs[i];
        for (std::size_t i = 0; i < d.size(); ++i) d[i] -= b[i];
        const char* names[] = {"once", "adaptive, 1.25", "adaptive, 10", "adaptive, 100", "always"};
        std::printf("  %-15s %5zu it%s %6zu products %5zu repeated  residual %.1e  error %.1e  %8.4f s\n", names[mode], r.iterations,
                    r.converged ? "  " : " *", r.matvecs, r.reprojected, norm(d) / norm(b), norm(e) / norm(xs), r.seconds);
    }
}

// ABS-Craig on compatible systems with cond(A) = cond: 3 shapes, 3 distributions of the singular values, 4 seeds.
// A system is solved when the TRUE residual is within the tolerance (the test of absp_dsparse_krylov).
void craig_systems(double cond, double tol) {
    struct Row { const char* name; double kappa; int always; bool plain; int solved; std::size_t iterations, products; double seconds, log_error; };
    Row rows[] = {{"ABS-Craig, once", 0, 0, false, 0, 0, 0, 0, 0},           {"ABS-Craig, adaptive, 1.25", 1.25, 0, false, 0, 0, 0, 0, 0},
                  {"ABS-Craig, adaptive, 2", 2, 0, false, 0, 0, 0, 0, 0},    {"ABS-Craig, adaptive, 100", 100, 0, false, 0, 0, 0, 0, 0},
                  {"ABS-Craig, always", 0, 1, false, 0, 0, 0, 0, 0},         {"Craig, residuals re-orth.", 0, 0, true, 0, 0, 0, 0, 0},
                  {"Craig, directions as well", 0, 1, true, 0, 0, 0, 0, 0}};
    int systems = 0;
    const std::size_t shapes[3][2] = {{120, 120}, {80, 160}, {150, 100}};
    for (const auto& shape : shapes)
        for (int values = 0; values < 3; ++values)
            for (unsigned seed = 1; seed <= 4; ++seed) {
                const std::size_t m = shape[0], n = shape[1], k = std::min(m, n);
                const Matrix U = MgsFactorization(testing::random_matrix(m, k, seed)).Q, V = MgsFactorization(testing::random_matrix(n, k, seed + 50)).Q;
                const Vector c = testing::random_vector(k, seed + 9);
                Matrix A(m, n);
                Vector xs(n, 0.0);                             // in the span of the rows: the solution of minimum norm
                for (std::size_t t = 0; t < k; ++t) {
                    const double f = double(t) / double(k - 1);
                    const double s = values == 0 ? std::pow(cond, -f)                                       // geometric progression
                                   : values == 1 ? (t < k / 2 ? 1.0 : 1.0 / cond) * (1.0 + f)               // two groups
                                                 : (t + 5 < k ? 1.0 / (1.0 + f) : std::pow(cond, -double(t + 6 - k) / 5.0));   // five small ones
                    for (std::size_t j = 0; j < n; ++j) xs[j] += c[t] * V(j, t);
                    for (std::size_t i = 0; i < m; ++i)
                        for (std::size_t j = 0; j < n; ++j) A(i, j) += U(i, t) * s * V(j, t);
                }
                const Vector b = matvec(A, xs);
                ++systems;
                for (Row& q : rows) {
                    IterativeOptions o;
                    o.tol = tol, o.reproject_kappa = q.kappa, o.reprojections = q.always;
                    o.reorthogonalize = q.plain, o.reorthogonalize_directions = q.plain && q.always;
                    const IterativeResult r = q.plain ? craig(A, b, o) : abs_craig(A, b, o);
                    const double relative = residual_norm(A, r.x, b) / norm(b);
                    Vector e = r.x;
                    for (std::size_t j = 0; j < n; ++j) e[j] -= xs[j];
                    q.solved += relative <= tol || (r.converged && relative <= 10 * tol);
                    q.iterations += r.iterations, q.products += r.matvecs, q.seconds += r.seconds;
                    q.log_error += std::log10(norm(e) / norm(xs) + 1e-17);
                }
            }
    std::printf("\n3. cond = %.0e, tol = %.0e, %d systems\n", cond, tol, systems);
    for (const Row& q : rows)
        std::printf("  %-28s solved %2d  iterations %6zu  products %6zu  %.3f s  mean log10(error) %6.2f\n", q.name, q.solved, q.iterations, q.products,
                    q.seconds, q.log_error / systems);
}
}  // namespace

int main() {
    std::setvbuf(stdout, nullptr, _IONBF, 0);
    {
        const std::size_t n = 300;                          // well-conditioned; 500 in the paper
        Matrix A = testing::random_matrix(n, n, 1);
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = 0; j < i; ++j) A(i, j) = A(j, i) = 0.5 * (A(i, j) + A(j, i));
        for (std::size_t i = 0; i < n; ++i) A(i, i) += 45.0;
        directions("1a. random symmetric positive definite, n = 300", A);
    }
    for (std::size_t n : {10, 20}) {                        // the difficult matrix of the paper
        Matrix A(n, n, 1.0);
        for (std::size_t i = 1; i < n; ++i)
            for (std::size_t j = 1; j < n; ++j) A(i, j) = A(i - 1, j) + A(i, j - 1);
        directions(("1b. Pascal matrix, n = " + std::to_string(n)).c_str(), A);
    }
    for (double cond : {1e4, 1e8}) {
        const std::size_t n = 200;
        const Matrix U = MgsFactorization(testing::random_matrix(n, n, 1)).Q;
        Matrix A(n, n);
        for (std::size_t k = 0; k < n; ++k)
            for (std::size_t i = 0; i < n; ++i)
                for (std::size_t j = 0; j < n; ++j) A(i, j) += U(i, k) * std::pow(cond, -double(k) / double(n - 1)) * U(j, k);
        char title[80];
        std::snprintf(title, sizeof title, "1c. eigenvalues in geometric progression, cond = %.0e, n = 200", cond);
        directions(title, A);
        const auto cg_ = [](const Matrix& M, const Vector& b, IterativeOptions o) { return abs_cg(M, b, o); };
        const auto gm = [](const Matrix& M, const Vector& b, IterativeOptions o) { return abs_gmres(M, b, o); };
        const auto ls = [](const Matrix& M, const Vector& b, IterativeOptions o) { return abs_lsqr(M, b, o); };
        const auto cr = [](const Matrix& M, const Vector& b, IterativeOptions o) { return abs_craig(M, b, o); };
        for (double tol : {1e-8, 1e-12}) {
            iterate("2a. ABS-CG, the same matrix", A, tol, 0, cg_);
            iterate("2b. ABS-GMRES, the same matrix", A, tol, 0, gm);
            iterate("2c. ABS-LSQR, the same matrix", A, tol, 0, ls);
            iterate("2d. ABS-Craig, the same matrix", A, tol, 0, cr);
        }
    }
    iterate("2e. ABS-CG, Poisson 80 x 80", problems::poisson2d(80), 1e-10, 0, [](const SparseMatrix& M, const Vector& b, IterativeOptions o) { return abs_cg(M, b, o); });
    iterate("2f. ABS-GMRES, convection-diffusion 60 x 60", problems::convection_diffusion2d(60, 0.5), 1e-10, 0,
            [](const SparseMatrix& M, const Vector& b, IterativeOptions o) { return abs_gmres(M, b, o); });
    iterate("2g. ABS-LSQR, convection-diffusion 30 x 30", problems::convection_diffusion2d(30, 0.5), 1e-10, 0,
            [](const SparseMatrix& M, const Vector& b, IterativeOptions o) { return abs_lsqr(M, b, o); });
    iterate("2h. ABS-Craig, convection-diffusion 30 x 30", problems::convection_diffusion2d(30, 0.5), 1e-10, 0,
            [](const SparseMatrix& M, const Vector& b, IterativeOptions o) { return abs_craig(M, b, o); });
    for (double cond : {1e2, 1e4, 1e6, 1e8, 1e10})
        for (double tol : {1e-8, 1e-12}) craig_systems(cond, tol);
}

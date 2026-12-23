// benchmark_optimal_scaling.cpp - does the optimally conditioned scaling of Spedicato and Yang (1990)
// make ABS methods more accurate?  The paper has no experiments; this program supplies them.
//
//   Table 1  error of several methods in four forms, on matrices with prescribed condition number
//   Table 2  cond(B) = 1 against the norm of the Abaffian, for updates further and further from Huang
//   Table 3  time
//
// Usage: benchmark_optimal_scaling [n = 100] [systems = 11]
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <random>

#include "absla/absla.hpp"
using namespace absla;

static Vector uniform(std::size_t n, std::mt19937& g) {
    std::uniform_real_distribution<double> d(-1, 1);
    Vector v(n);
    for (double& t : v) t = d(g);
    return v;
}
static double median(std::vector<double> v) {
    std::nth_element(v.begin(), v.begin() + std::ptrdiff_t(v.size() / 2), v.end());
    return v[v.size() / 2];
}
static double rel_err(const Vector& x, const Vector& y) {
    double e = 0;
    for (std::size_t i = 0; i < y.size(); ++i) e += (x[i] - y[i]) * (x[i] - y[i]);
    return std::sqrt(e) / norm(y);
}
// Random orthogonal matrix (Gram-Schmidt, twice).
static Matrix orthogonal(std::size_t n, std::mt19937& g) {
    std::normal_distribution<double> d;
    Matrix Q(n, n);
    for (double& t : Q.data) t = d(g);
    for (std::size_t i = 0; i < n; ++i) {
        for (int pass = 0; pass < 2; ++pass)
            for (std::size_t j = 0; j < i; ++j) {
                const double c = dot(Q.row(i), Q.row(j), n);
                for (std::size_t k = 0; k < n; ++k) Q(i, k) -= c * Q(j, k);
            }
        const double q = norm(Q.row(i), n);
        for (std::size_t k = 0; k < n; ++k) Q(i, k) /= q;
    }
    return Q;
}
// A = U D V^T, singular values from 1 to 1/cond in geometric progression.
static Matrix with_condition(std::size_t n, double cond, std::mt19937& g) {
    Matrix U = orthogonal(n, g);
    const Matrix V = orthogonal(n, g);
    for (std::size_t j = 0; j < n; ++j) {
        const double s = std::pow(cond, -double(j) / double(n - 1));
        for (std::size_t i = 0; i < n; ++i) U(i, j) *= s;
    }
    return matmul(U, V);
}
// Gaussian elimination with partial pivoting, the usual yardstick.
static Vector lu_solve(Matrix A, Vector b) {
    const std::size_t n = A.rows;
    for (std::size_t k = 0; k < n; ++k) {
        std::size_t q = k;
        for (std::size_t i = k + 1; i < n; ++i) if (std::fabs(A(i, k)) > std::fabs(A(q, k))) q = i;
        if (q != k) { std::swap_ranges(A.row(k), A.row(k) + n, A.row(q)); std::swap(b[k], b[q]); }
        for (std::size_t i = k + 1; i < n; ++i) {
            const double f = A(i, k) / A(k, k);
            for (std::size_t j = k; j < n; ++j) A(i, j) -= f * A(k, j);
            b[i] -= f * b[k];
        }
    }
    for (std::size_t i = n; i-- > 0;) {
        for (std::size_t j = i + 1; j < n; ++j) b[i] -= A(i, j) * b[j];
        b[i] /= A(i, i);
    }
    return b;
}
// Huang with an oblique update: cos(angle(w_i, s_i)) = cosine, random otherwise.
static Parameters oblique(double cosine) {
    Parameters P = params::huang();
    char name[40];
    std::snprintf(name, sizeof name, "oblique Huang, cos = %g", cosine);
    P.name = name;
    auto g = std::make_shared<std::mt19937>(5);
    P.on_start = [g]() { g->seed(5); };
    P.w = [g, cosine](const State& st) {
        const std::size_t n = st.s.size();
        const double ns = norm(st.s);
        Vector w = uniform(n, *g);
        const double q = dot(w, st.s) / (ns * ns);
        for (std::size_t k = 0; k < n; ++k) w[k] -= q * st.s[k];
        const double nw = norm(w), sine = std::sqrt(1 - cosine * cosine);
        for (std::size_t k = 0; k < n; ++k) w[k] = sine * w[k] / nw + cosine * st.s[k] / ns;
        return w;
    };
    return P;
}
// Arbitrary parameters: z_i = w_i random.
static Parameters random_parameters() {
    Parameters P;
    P.uses_residual = false;
    P.name = "z = w random";
    auto g = std::make_shared<std::mt19937>(6);
    P.on_start = [g]() { g->seed(6); };
    P.z = [g](const State& st) { return uniform(st.A.cols, *g); };
    return P;
}

int main(int argc, char** argv) {
    const std::size_t n = argc > 1 ? std::strtoul(argv[1], nullptr, 10) : 100;
    const int systems = argc > 2 ? std::atoi(argv[2]) : 11;

    // The tolerances are switched off: here we want the error, not a verdict on the rank.
    Options plain, rep;
    plain.dep_tol = rep.dep_tol = 1e-17;
    plain.res_tol = rep.res_tol = 1e300;
    rep.reprojections = 1;
    OptimalScalingOptions opt;
    opt.dep_tol = plain.dep_tol;
    opt.res_tol = plain.res_tol;
    OptimalScalingOptions old = opt;
    old.original_violation = true;

    std::printf("Table 1. Relative error of x, n = %zu, median of %d systems\n", n, systems);
    std::printf("  cond(B): update matrix of the plain form.  'old step': optimally conditioned, but with the\n"
                "  step length of the original equation\n");
    const std::vector<Parameters> methods = {params::huang(), params::implicit_lu_pivot(), params::implicit_lu(),
                                             params::implicit_qr(), oblique(0.9), oblique(0.5), random_parameters()};
    for (double cond : {1e2, 1e6, 1e10, 1e13}) {
        std::vector<std::vector<double>> e[6];
        for (auto& t : e) t.resize(methods.size());
        std::vector<double> lu;
        for (int k = 0; k < systems; ++k) {
            std::mt19937 g(1000 + unsigned(k));
            const Matrix A = with_condition(n, cond, g);
            const Vector xs = uniform(n, g), b = matvec(A, xs);
            lu.push_back(rel_err(lu_solve(A, b), xs));
            for (std::size_t q = 0; q < methods.size(); ++q) {
                auto W = std::make_shared<std::vector<Vector>>();
                const auto p = solve_generic(A, b, record_updates(methods[q], W), plain);
                const auto o = solve_optimally_conditioned(A, b, methods[q], opt);
                e[0][q].push_back(condition_number(update_matrix(A, p.V, *W)));
                e[1][q].push_back(rel_err(p.x, xs));
                e[2][q].push_back(rel_err(solve_generic(A, b, methods[q], rep).x, xs));
                e[3][q].push_back(rel_err(solve_optimally_conditioned(A, b, methods[q], old).x, xs));
                e[4][q].push_back(rel_err(o.x, xs));
                e[5][q].push_back(condition_number(update_matrix(A, o.V, o.H.G)) - 1);
            }
        }
        std::printf("\n  cond(A) = %.0e, LU with partial pivoting %.1e\n", cond, median(lu));
        std::printf("  %-36s %9s %9s %9s %9s %9s %11s\n", "", "cond(B)", "plain", "reproj.", "old step", "optimal", "cond(B) - 1");
        for (std::size_t q = 0; q < methods.size(); ++q) {
            std::printf("  %-36s", methods[q].name.c_str());
            for (int t = 0; t < 5; ++t) std::printf(" %9.1e", median(e[t][q]));
            std::printf(" %11.1e\n", median(e[5][q]));
        }
    }

    std::printf("\nTable 2. cond(B) = 1 does not bound the Abaffian: n = %zu, cond(A) = 1e6\n", n);
    std::printf("  largest values over the steps n/2, 3n/4, 9n/10, n - 2, n - 1; ||x_i|| relative to the solution\n");
    std::printf("  %-10s %12s %10s %10s %10s %16s\n", "cos(w, s)", "cond(B) - 1", "||H_i||", "||x_i||", "error x", "error min. norm");
    for (double c : {1.0, 0.99, 0.9, 0.5, 0.1}) {
        std::vector<double> t[5];
        for (int k = 0; k < systems; ++k) {
            std::mt19937 g(1000 + unsigned(k));
            const Matrix A = with_condition(n, 1e6, g);
            const Vector xs = uniform(n, g), b = matvec(A, xs);
            double cb = 0, h = 0, xi = 0;
            for (std::size_t steps : {n / 2, 3 * n / 4, 9 * n / 10, n - 2, n - 1}) {
                const auto part = solve_optimally_conditioned(A, b, oblique(c), opt, {}, steps);
                cb = std::max(cb, condition_number(update_matrix(A, part.V, part.H.G)) - 1);
                h = std::max(h, projector_norm(part.H));
                xi = std::max(xi, norm(part.x) / norm(xs));
            }
            OptimalScalingOptions mn = opt;
            mn.update = UpdateChoice::MinimalNorm;
            t[0].push_back(cb);
            t[1].push_back(h);
            t[2].push_back(xi);
            t[3].push_back(rel_err(solve_optimally_conditioned(A, b, oblique(c), opt).x, xs));
            t[4].push_back(rel_err(solve_optimally_conditioned(A, b, oblique(c), mn).x, xs));
        }
        std::printf("  %-10g %12.1e %10.1e %10.1e %10.1e %16.1e\n", c, median(t[0]), median(t[1]), median(t[2]), median(t[3]), median(t[4]));
    }

    const std::size_t N = 4 * n;
    std::printf("\nTable 3. Seconds, Huang's parameters, n = %zu (best of 3)\n", N);
    std::mt19937 g(7);
    Matrix A(N, N);
    for (double& t : A.data) t = std::uniform_real_distribution<double>(-1, 1)(g);
    const Vector b = matvec(A, uniform(N, g));
    auto best = [](auto f) {
        double t = 1e300;
        for (int k = 0; k < 3; ++k) {
            const auto t0 = std::chrono::steady_clock::now();
            f();
            t = std::min(t, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
        }
        return t;
    };
    double sink = 0;
    std::printf("  %-44s %8.3f\n", "solve_limited_memory, no reprojection", best([&] { sink += solve_limited_memory(A, b, params::huang(), plain).x[0]; }));
    std::printf("  %-44s %8.3f\n", "solve_limited_memory, reprojection", best([&] { sink += solve_limited_memory(A, b, params::huang(), rep).x[0]; }));
    std::printf("  %-44s %8.3f\n", "solve_optimally_conditioned", best([&] { sink += solve_optimally_conditioned(A, b, params::huang(), opt).x[0]; }));
    std::printf("  %-44s %8.3f\n", "solve_block_huang (modified Huang)", best([&] { sink += solve_block_huang(A, b).x[0]; }));
    return std::isfinite(sink) ? 0 : 1;
}

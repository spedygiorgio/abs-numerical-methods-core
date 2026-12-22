// benchmark_nonlinear_ls.cpp - nonlinear least squares: the ABS sweeps against Gauss-Newton and
// Levenberg-Marquardt, which are the "Frozen" variant of the same code (same linear algebra, same
// damping, same stopping rules), so that only the evaluation points differ.
//
// Part 1  More-Garbow-Hillstrom problems from the standard starting point, pure methods.
// Part 2  the same with damping, and from x0, 10 x0, 100 x0.
// Part 3  local theory on random minimisers: how many attract each method, and how fast.
// Part 4  the same minimisers reached by the complete damped solvers.
// Part 5  a larger curve fit: time.
//
// "work" = evaluations of f + directional derivatives, i.e. the cost counted in evaluations of the
// whole vector f (a directional derivative costs one evaluation with finite differences and about
// two with forward differentiation).  A run is "solved" when F agrees with a published minimum.
#include <algorithm>
#include <cstdio>
#include <random>
#include <string>
#include <vector>

#include "absla/absla.hpp"

using namespace absla;
using nlsproblems::LsProblem;

static const LsSweep kSweeps[] = {LsSweep::Frozen, LsSweep::Predicted, LsSweep::Columns, LsSweep::Refreshed, LsSweep::Full};
static const char* kPure[] = {"Gauss-Newton", "ABS predicted", "ABS columns", "ABS refreshed", "ABS full"};
static const char* kDamped[] = {"Levenberg-Marquardt", "ABS predicted", "ABS columns", "ABS refreshed", "ABS full"};

static bool solved(const LsProblem& P, const NonlinearLsResult& r) {
    for (double Fs : P.minima)
        if (std::fabs(r.F - Fs) <= 1e-5 * Fs + 1e-16) return r.converged;
    return false;
}
static long long work(const NonlinearLsResult& r) { return r.stats.f_evals + r.stats.jvps; }
static NonlinearLsResult run(const LsProblem& P, const Vector& x0, LsSweep s, LsGlobalization g) {
    NonlinearLsOptions o;
    o.sweep = s;
    o.globalization = g;
    o.max_iter = 1000;
    return solve_nonlinear_least_squares(P.prob, x0, o);
}

// Prints solved counts, and medians and totals over the runs solved by the first FOUR methods
// (Full is too expensive to be a candidate; it is listed for reference).
static void summary(const std::vector<std::vector<NonlinearLsResult>>& R,
                    const std::vector<std::vector<bool>>& ok, const char* const* names) {
    std::vector<std::size_t> common;
    for (std::size_t p = 0; p < R.size(); ++p)
        if (ok[p][0] && ok[p][1] && ok[p][2] && ok[p][3]) common.push_back(p);
    std::printf("%-22s %10s | on the %zu runs solved by the first four: %8s %8s %14s %14s\n", "method", "solved",
                common.size(), "sweeps", "work", "sweeps/first", "work/first");
    for (int k = 0; k < 5; ++k) {
        int count = 0;
        for (std::size_t p = 0; p < R.size(); ++p) count += ok[p][k];
        long long sw = 0, wk = 0;
        double ls = 0.0, lw = 0.0;      // geometric means of the ratios to the first method
        bool all = true;
        for (std::size_t p : common) {
            all = all && ok[p][k];
            sw += R[p][k].stats.sweeps;
            wk += work(R[p][k]);
            ls += std::log(double(R[p][k].stats.sweeps) / R[p][0].stats.sweeps);
            lw += std::log(double(work(R[p][k])) / double(work(R[p][0])));
        }
        const double c = double(std::max<std::size_t>(common.size(), 1));
        std::printf("%-22s %5d /%3zu | %40s %8lld %8lld %14.2f %14.2f%s\n", names[k], count, R.size(), "", sw, wk,
                    std::exp(ls / c), std::exp(lw / c), all ? "" : "  (not all solved)");
    }
    std::printf("\n");
}

static void part12(LsGlobalization g, const std::vector<double>& scales, bool table) {
    const bool pure = g == LsGlobalization::None;
    const char* const* names = pure ? kPure : kDamped;
    std::vector<std::vector<NonlinearLsResult>> R;
    std::vector<std::vector<bool>> ok;
    if (table) {
        std::printf("sweeps (work); '-' = published minimum not reached\n%-22s %3s", "problem", "n");
        for (int k = 0; k < 5; ++k) std::printf(" %20s", names[k]);
        std::printf("\n");
    }
    for (const LsProblem& P : nlsproblems::more_garbow_hillstrom())
        for (double sc : scales) {
            if (sc != 1.0 && norm(P.x0) == 0.0) continue;   // x0 = 0 cannot be scaled
            Vector x0 = P.x0;
            for (double& t : x0) t *= sc;
            R.emplace_back();
            ok.emplace_back();
            if (table) std::printf("%-22s %3zu", P.name.c_str(), P.prob.n);
            for (LsSweep s : kSweeps) {
                R.back().push_back(run(P, x0, s, g));
                ok.back().push_back(solved(P, R.back().back()));
                if (!table) continue;
                char buf[64];
                std::snprintf(buf, sizeof buf, "%d (%lld)", R.back().back().stats.sweeps, work(R.back().back()));
                std::printf(" %20s", ok.back().back() ? buf : "-");
            }
            if (table) std::printf("\n");
        }
    std::printf("\n");
    summary(R, ok, names);
}

// Spectral radius through repeated squaring (K^1024), enough for two digits.
static double spectral_radius(Matrix M) {
    double lg = 0.0;
    int power = 1;
    for (int k = 0; k < 10; ++k) {
        double s = 0.0;
        for (double v : M.data) s = std::max(s, std::fabs(v));
        if (s == 0.0) return 0.0;
        for (double& v : M.data) v /= s;
        lg += std::log(s) / power;
        M = matmul(M, M);
        power *= 2;
    }
    return std::exp(lg + std::log(std::max(norm(M.data.data(), M.data.size()), 1e-300)) / power);
}
// Positive definiteness by attempting a Cholesky factorisation.
static bool positive_definite(Matrix G) {
    for (std::size_t k = 0; k < G.rows; ++k) {
        if (!(G(k, k) > 1e-10)) return false;
        for (std::size_t i = k + 1; i < G.rows; ++i)
            for (std::size_t j = k + 1; j < G.rows; ++j) G(i, j) -= G(i, k) * G(k, j) / G(k, k);
    }
    return true;
}

static void part3() {
    // Predicted has the same local matrix as Columns, so three methods are enough here.
    const LsSweep local[] = {LsSweep::Frozen, LsSweep::Columns, LsSweep::Refreshed};
    std::printf("=== Part 3: local convergence, random proper minimisers (J 2n x n normal, S symmetric) ===\n");
    std::printf("size = ||S|| relative to ||J^T J|| (Frobenius); attracted = spectral radius < 1\n");
    std::printf("%3s %6s %7s | %28s | %33s\n", "n", "size", "cases", "% attracted: GN  col  refr", "median rate where GN converges");
    std::mt19937 rng(7);
    std::normal_distribution<double> N;
    for (std::size_t n : {2, 5, 10})
        for (double size : {0.1, 0.3, 0.6, 1.0}) {
            int cases = 0, conv[3] = {0, 0, 0}, faster[3] = {0, 0, 0};
            std::vector<double> rate[3];
            for (int trial = 0; trial < 20000 && cases < 500; ++trial) {
                Matrix J(2 * n, n), S(n, n);
                for (double& v : J.data) v = N(rng);
                for (std::size_t i = 0; i < n; ++i)
                    for (std::size_t j = 0; j <= i; ++j) S(i, j) = S(j, i) = N(rng);
                Matrix G = matmul(transpose(J), J);
                const double f = size * norm(G.data.data(), n * n) / norm(S.data.data(), n * n);
                for (std::size_t k = 0; k < n * n; ++k) { S.data[k] *= f; G.data[k] += S.data[k]; }
                if (!positive_definite(G)) continue;
                ++cases;
                double r[3];
                for (int k = 0; k < 3; ++k) r[k] = spectral_radius(local_iteration_matrix(J, S, local[k]));
                for (int k = 0; k < 3; ++k) {
                    conv[k] += r[k] < 1.0;
                    if (r[0] < 1.0) { rate[k].push_back(r[k]); faster[k] += r[k] < r[0]; }
                }
            }
            if (cases < 100) { std::printf("%3zu %6.1f   too few proper minimisers\n", n, size); continue; }
            double med[3] = {0, 0, 0};
            for (int k = 0; k < 3; ++k) {
                if (rate[k].empty()) continue;
                std::nth_element(rate[k].begin(), rate[k].begin() + long(rate[k].size() / 2), rate[k].end());
                med[k] = rate[k][rate[k].size() / 2];
            }
            const double g = std::max(1, conv[0]);
            std::printf("%3zu %6.1f %7d | %12.1f %6.1f %6.1f   |", n, size, cases, 100.0 * conv[0] / cases,
                        100.0 * conv[1] / cases, 100.0 * conv[2] / cases);
            if (conv[0] == 0) { std::printf("   Gauss-Newton never converges\n"); continue; }
            std::printf(" %6.2f %6.2f %6.2f   faster than GN: col %.0f%%, refr %.0f%%\n", med[0], med[1], med[2],
                        100.0 * faster[1] / g, 100.0 * faster[2] / g);
        }
    std::printf("\n");
}

static void part4() {
    std::printf("=== Part 4: damped solvers on random minimisers, start at distance 0.1, gtol 1e-8 ===\n");
    std::printf("%3s %6s %6s | medians, sweeps (work):", "n", "size", "cases");
    for (int k = 0; k < 4; ++k) std::printf(" %20s", kDamped[k]);
    std::printf(" | predicted cheaper than LM\n");
    std::mt19937 rng(8);
    std::normal_distribution<double> N;
    for (std::size_t n : {2, 5, 10})
        for (double size : {0.0, 0.1, 0.3}) {
            std::vector<int> sw[4];
            std::vector<long long> wk[4];
            int cases = 0, cheaper = 0, failed = 0;
            for (int trial = 0; trial < 20000 && cases < 200; ++trial) {
                Matrix J(2 * n, n), S(n, n);
                for (double& v : J.data) v = N(rng);
                for (std::size_t i = 0; i < n; ++i)
                    for (std::size_t j = 0; j <= i; ++j) S(i, j) = S(j, i) = N(rng);
                Matrix G = matmul(transpose(J), J);
                const double f = size * norm(G.data.data(), n * n) / norm(S.data.data(), n * n);
                for (std::size_t k = 0; k < n * n; ++k) { S.data[k] *= f; G.data[k] += S.data[k]; }
                Vector x0(n);
                for (double& v : x0) v = N(rng);
                const double xn = norm(x0);
                for (double& v : x0) v *= 0.1 / xn;
                if (!positive_definite(G)) continue;
                const auto P = nlsproblems::quadratic_residual_problem(J, S);
                NonlinearLsResult r[4];
                bool all = true;
                for (int k = 0; k < 4; ++k) {
                    NonlinearLsOptions o;
                    o.sweep = kSweeps[k];
                    o.gtol = 1e-8;
                    o.max_iter = 5000;
                    r[k] = solve_nonlinear_least_squares(P, x0, o);
                    all = all && r[k].converged && std::fabs(r[k].F - 1.0) < 1e-10;   // F* = 1 at x* = 0
                }
                ++cases;
                if (!all) { ++failed; continue; }   // another stationary point was reached
                cheaper += work(r[1]) < work(r[0]);
                for (int k = 0; k < 4; ++k) { sw[k].push_back(r[k].stats.sweeps); wk[k].push_back(work(r[k])); }
            }
            std::printf("%3zu %6.1f %6zu |                        ", n, size, sw[0].size());
            for (int k = 0; k < 4; ++k) {
                std::sort(sw[k].begin(), sw[k].end());
                std::sort(wk[k].begin(), wk[k].end());
                char buf[64];
                std::snprintf(buf, sizeof buf, "%d (%lld)", sw[k][sw[k].size() / 2], wk[k][wk[k].size() / 2]);
                std::printf(" %20s", buf);
            }
            std::printf(" | %.0f%%   (excluded: %d)\n", 100.0 * cheaper / double(sw[0].size()), failed);
        }
    std::printf("\n");
}

static void part5() {
    std::printf("=== Part 5: fit of a sum of K Gaussian peaks (3K parameters), noisy data, damped ===\n");
    std::printf("%5s %6s %-22s %7s %7s %12s %10s\n", "n", "m", "method", "sweeps", "work", "F", "ms");
    for (int K : {4, 10, 20}) {
        const std::size_t n = 3 * std::size_t(K), m = 1000;
        std::mt19937 rng(3);
        std::normal_distribution<double> N;
        Vector y(m, 0.0), x0(n);
        for (int k = 0; k < K; ++k) {                 // true peaks at k, starting guess perturbed
            const double height = 1.0 + 0.5 * std::sin(3.0 * k), width = 0.35 + 0.05 * (k % 3);
            for (std::size_t i = 0; i < m; ++i) {
                const double t = -1.0 + (K + 1.0) * double(i) / double(m), z = (t - k) / width;
                y[i] += height * std::exp(-0.5 * z * z);
            }
            x0[3 * k] = 1.0;
            x0[3 * k + 1] = k + 0.15 * std::cos(5.0 * k);
            x0[3 * k + 2] = 0.5;
        }
        for (double& v : y) v += 0.05 * N(rng);
        const auto P = make_least_squares_problem(m, n, [y, K, m](const auto* x, auto* r) {
            for (std::size_t i = 0; i < m; ++i) {
                const double t = -1.0 + (K + 1.0) * double(i) / double(m);
                r[i] = -y[i];
                for (int k = 0; k < K; ++k) {
                    auto z = (t - x[3 * k + 1]) / x[3 * k + 2];
                    r[i] += x[3 * k] * exp(-0.5 * z * z);
                }
            }
        });
        for (int k = 0; k < 4; ++k) {
            NonlinearLsOptions o;
            o.sweep = kSweeps[k];
            double best = 1e300;
            NonlinearLsResult r;
            for (int rep = 0; rep < 3; ++rep) {
                r = solve_nonlinear_least_squares(P, x0, o);
                best = std::min(best, r.stats.seconds);
            }
            std::printf("%5zu %6zu %-22s %7d %7lld %12.8f %10.1f %s\n", n, m, kDamped[k], r.stats.sweeps, work(r), r.F,
                        1e3 * best, r.converged ? "" : "(not converged)");
        }
    }
}

int main() {
    std::printf("=== Part 1: pure methods (no damping), standard starting points ===\n");
    part12(LsGlobalization::None, {1.0}, true);
    std::printf("=== Part 2a: damped methods, standard starting points ===\n");
    part12(LsGlobalization::Damped, {1.0}, true);
    std::printf("=== Part 2b: starting points x0, 10 x0, 100 x0 ===\n--- pure\n");
    part12(LsGlobalization::None, {1.0, 10.0, 100.0}, false);
    std::printf("--- damped\n");
    part12(LsGlobalization::Damped, {1.0, 10.0, 100.0}, false);
    part3();
    part4();
    part5();
}

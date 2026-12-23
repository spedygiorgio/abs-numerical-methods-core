// stochastic_systems.cpp - systems A xi = eta with a random right-hand side (stochastic.hpp).
//
//   Part 1  the example of Han, Xia, Del Popolo (arXiv:math/0105168, section 5)
//   Part 2  how much the choice of the ABS method changes the uncertainty of the solution
//   Part 3  coverage of the intervals for the step lengths: standard deviation or variance?
//
// Usage: stochastic_systems [n = 60] [systems = 101]
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <random>

#include "absla/absla.hpp"
using namespace absla;

static double trace(const Matrix& X) {
    double t = 0;
    for (std::size_t i = 0; i < X.rows; ++i) t += X(i, i);
    return t;
}

int main(int argc, char** argv) {
    const std::size_t n = argc > 1 ? std::strtoul(argv[1], nullptr, 10) : 60;
    const int systems = argc > 2 ? std::atoi(argv[2]) : 101;

    // ---- Part 1 ------------------------------------------------------------------------------------------
    std::printf("1. Example of math/0105168: 3 equations, 6 unknowns, eta ~ N((6, 12, 2), I), xi_1 = (1, .., 1)\n");
    Matrix A(3, 6);
    A.data = {1, 3, -1, 0, 2, 0,   0, -2, 4, 1, 0, 0,   0, -4, 1, 0, -2, 1};
    const NormalLaw eta{{6, 12, 2}, Matrix::identity(3)}, start{Vector(6, 1.0), {}};
    Parameters paper = params::huang();                                // z_i = a_i ...
    paper.w = [](const State& st) { return unit(st.A.cols, st.i); };   // ... and w_i = e_i, as in their numbers
    paper.name = "z = a_i, w = e_i (numbers printed in the paper)";
    for (const Parameters& P : {paper, params::huang()}) {
        const auto R = solve_stochastic(A, eta, P, {}, start);
        std::printf("\n  %s\n", P.name.c_str());
        for (const auto& s : R.steps)
            std::printf("    step %zu: tau ~ N(%.4f, %.4f), alpha ~ N(%.4f, %.6f)\n", s.equation + 1, s.tau_mean, s.tau_var,
                        s.alpha_mean, s.alpha_var);
        std::printf("    mean and covariance of the solution (total variance %.3f)\n", trace(R.law.cov));
        for (std::size_t i = 0; i < 6; ++i) {
            std::printf("    %8.3f  |", R.law.mean[i]);
            for (std::size_t j = 0; j < 6; ++j) std::printf(" %7.3f", R.law.cov(i, j));
            std::printf("\n");
        }
    }

    // ---- Part 2 ------------------------------------------------------------------------------------------
    std::printf("\n2. Total variance of the solution divided by the minimum (Huang): A normal, eta ~ N(0, I), n = %zu\n", n);
    std::printf("   median and largest value of %d systems\n", systems);
    std::printf("   %6s %22s %22s %22s\n", "m", "implicit LX", "LU without pivoting", "z = w random");
    Parameters rnd;
    rnd.uses_residual = false;
    auto gz = std::make_shared<std::mt19937>(6);
    rnd.on_start = [gz]() { gz->seed(6); };
    rnd.z = [gz](const State& st) {
        std::normal_distribution<double> d;
        Vector z(st.A.cols);
        for (double& t : z) t = d(*gz);
        return z;
    };
    const Parameters others[3] = {params::implicit_lu_pivot(), params::implicit_lu(), rnd};
    StochasticOptions rep;
    rep.abs.reprojections = 1;
    for (std::size_t m : {n / 6, n / 2, 5 * n / 6, n - 1}) {
        std::vector<double> ratio[3];
        for (int k = 0; k < systems; ++k) {
            std::mt19937 g(100 + unsigned(k));
            std::normal_distribution<double> d;
            Matrix B(m, n);
            for (double& t : B.data) t = d(g);
            const NormalLaw e{Vector(m, 0.0), Matrix::identity(m)};
            const double best = trace(solve_stochastic(B, e, params::huang(), rep).law.cov);
            for (int q = 0; q < 3; ++q) ratio[q].push_back(trace(solve_stochastic(B, e, others[q], rep).law.cov) / best);
        }
        std::printf("   %6zu", m);
        for (auto& r : ratio) {
            std::sort(r.begin(), r.end());
            std::printf("  %9.3g  %9.3g", r[r.size() / 2], r.back());
        }
        std::printf("\n");
    }

    // ---- Part 3 ------------------------------------------------------------------------------------------
    std::printf("\n3. Share of 100000 outcomes with |alpha_i - E alpha_i| <= k d, first example, expected 0.6827 0.9545 0.9973\n");
    const auto R = solve_stochastic(A, eta, paper, {}, start);
    std::mt19937 g(7);
    std::normal_distribution<double> d;
    int in_sd[3][3] = {}, in_var[3][3] = {};
    const int outcomes = 100000;
    const auto run = solve_generic(A, eta.mean, paper, {}, start.mean);   // the directions p_i
    for (int k = 0; k < outcomes; ++k) {
        Vector x = start.mean, b = eta.mean;
        for (double& t : b) t += d(g);
        for (std::size_t i = 0; i < 3; ++i) {
            const double alpha = (dot(run.U[i], x) - b[i]) / dot(run.U[i], run.P[i]);
            for (std::size_t c = 0; c < 6; ++c) x[c] -= alpha * run.P[i][c];
            const double off = std::fabs(alpha - R.steps[i].alpha_mean), var = R.steps[i].alpha_var;
            for (int q = 0; q < 3; ++q) {
                in_sd[i][q] += off <= (q + 1) * std::sqrt(var);
                in_var[i][q] += off <= (q + 1) * var;
            }
        }
    }
    for (std::size_t i = 0; i < 3; ++i) {
        std::printf("   alpha_%zu   d = standard deviation:", i + 1);
        for (int q = 0; q < 3; ++q) std::printf(" %.4f", double(in_sd[i][q]) / outcomes);
        std::printf("    d = variance (2001 text):");
        for (int q = 0; q < 3; ++q) std::printf(" %.4f", double(in_var[i][q]) / outcomes);
        std::printf("\n");
    }
    return 0;
}

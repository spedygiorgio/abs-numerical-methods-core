// benchmark_nonlinear_multistep.cpp - multistep and quasi-Newton ABS against Newton, the plain
// nonlinear ABS and Broyden.  The 2007 survey of Galantai and Spedicato reports conclusions of
// Jeney's experiments but no tables, so the runs below check those conclusions on our problems.
//
// Part 1  multistep (N3): iterations and cost to reach 1e-10 as t grows.
// Part 2  quasi-Newton (N8-N11) against classical Broyden on a set of problems and starts.
// Part 3  cost per run for growing n.
//
// "f-ev" = evaluations of single components f_i; "F-equiv" = f-ev / n + derivatives / n, i.e. the
// total work on the function measured in evaluations of the whole vector F (a derivative costs
// one component, as with finite differences).
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

#include "absla/absla.hpp"

using namespace absla;
using namespace absla::nlproblems;

static double fequiv(const NonlinearResult& r, std::size_t n) {
    return double(r.stats.component_evals + r.stats.partial_derivatives) / double(n);
}
static NonlinearOptions options() {
    NonlinearOptions o;
    o.eps_f = 1e-10;
    o.max_iter = 200;
    o.line_search = true;
    return o;
}
static void row(const std::string& name, const std::string& method, const NonlinearResult& r, std::size_t n) {
    std::printf("%-26s %-28s %4d %6s %9.1f %12.3e %9.2f\n", name.c_str(), method.c_str(), r.stats.iterations,
                r.converged ? "yes" : "NO", fequiv(r, n), double(r.stats.multiplications), 1e3 * r.stats.seconds);
}
static void header() {
    std::printf("%-26s %-28s %4s %6s %9s %12s %9s\n", "function", "method", "it", "conv", "F-equiv", "mult", "ms");
}

static void part1() {
    std::printf("=== Part 1: multistep block ABS (N3), analytic gradients, ||F|| <= 1e-10 ===\n");
    header();
    for (const Problem& P : {schubert_broyden(100), scaled_start(schubert_broyden(100), 10.0), powell_singular(),
                             brown_almost_linear(20), extended_rosenbrock(100)}) {
        const std::size_t n = P.sys.n;
        row(P.name, "Newton", solve_nonlinear(P.sys, P.x0, NonlinearMethod::Newton, options()), n);
        for (int t = 0; t <= 4; ++t) {
            MultistepOptions m; m.extra_steps = t;
            row(P.name, "implicit LU, t=" + std::to_string(t), solve_multistep(P.sys, P.x0, m, options()), n);
        }
        std::printf("\n");
    }
}

struct QN { const char* name; QuasiNewtonForm form; int sweeps; bool moving; };
static const QN qns[] = {
    {"Broyden (inverse)", QuasiNewtonForm::InverseN8, 1, false},
    {"N8", QuasiNewtonForm::InverseN8, 1, true},
    {"Broyden (inverse), t=3", QuasiNewtonForm::InverseN8, 3, false},
    {"N10, t=3", QuasiNewtonForm::InverseN8, 3, true},
    {"Broyden (QR)", QuasiNewtonForm::QRN9, 1, false},
    {"N9", QuasiNewtonForm::QRN9, 1, true},
    {"Broyden (QR), t=3", QuasiNewtonForm::QRN9, 3, false},
    {"N11, t=3", QuasiNewtonForm::QRN9, 3, true},
};

static void part2() {
    std::printf("=== Part 2: quasi-Newton, problems x starting points {1, 1.1, 3, 10} x0 ===\n");
    std::vector<Problem> base = {extended_rosenbrock(10), powell_singular(), brown_almost_linear(4),
                                 brown_almost_linear(20), schubert_broyden(10), schubert_broyden(50),
                                 schubert_broyden(100)};
    std::vector<Problem> all;
    for (const Problem& b : base)
        for (double s : {1.0, 1.1, 3.0, 10.0}) all.push_back(scaled_start(b, s));
    const std::size_t K = sizeof qns / sizeof qns[0];
    for (bool restart : {false, true}) {
    std::printf(restart ? "--- with restart (recompute the Jacobian when ||F|| grows; not in the paper)\n"
                        : "--- as in the paper (one Jacobian only)\n");
    std::vector<std::vector<NonlinearResult>> res(all.size(), std::vector<NonlinearResult>(K));
    for (std::size_t p = 0; p < all.size(); ++p)
        for (std::size_t k = 0; k < K; ++k) {
            QuasiNewtonOptions q; q.form = qns[k].form; q.sweeps = qns[k].sweeps; q.moving = qns[k].moving;
            q.restart_on_increase = restart;
            res[p][k] = solve_quasi_newton(all[p].sys, all[p].x0, q, options());
        }
    // Totals are compared only on the runs that EVERY method solved, so that they are fair.
    std::printf("%-26s %8s %22s %22s\n", "method", "solved", "iterations (common)", "F-equiv (common)");
    int common = 0;
    for (std::size_t p = 0; p < all.size(); ++p) {
        bool every = true;
        for (std::size_t k = 0; k < K; ++k) every = every && res[p][k].converged;
        common += every;
    }
    for (std::size_t k = 0; k < K; ++k) {
        int solved = 0;
        long long its = 0;
        double fe = 0;
        for (std::size_t p = 0; p < all.size(); ++p) {
            solved += res[p][k].converged;
            bool every = true;
            for (std::size_t j = 0; j < K; ++j) every = every && res[p][j].converged;
            if (every) { its += res[p][k].stats.iterations; fe += fequiv(res[p][k], all[p].sys.n); }
        }
        std::printf("%-26s %5d/%zu %22lld %22.1f\n", qns[k].name, solved, all.size(), its, fe);
    }
    std::printf("(totals over the %d runs solved by all methods)\n\n", common);
    }
}

static void part3() {
    std::printf("=== Part 3: Schubert Broyden, growing n, ||F|| <= 1e-10 ===\n");
    header();
    for (std::size_t n : {100, 200, 400}) {
        Problem P = schubert_broyden(n);
        row(P.name, "Newton", solve_nonlinear(P.sys, P.x0, NonlinearMethod::Newton, options()), n);
        row(P.name, "ABS implicit LU", solve_nonlinear(P.sys, P.x0, NonlinearMethod::ImplicitLU, options()), n);
        MultistepOptions m; m.extra_steps = 3;
        row(P.name, "ABS implicit LU, t=3", solve_multistep(P.sys, P.x0, m, options()), n);
        for (const QN& k : {qns[1], qns[3], qns[5], qns[7]}) {
            QuasiNewtonOptions q; q.form = k.form; q.sweeps = k.sweeps; q.moving = k.moving;
            row(P.name, k.name, solve_quasi_newton(P.sys, P.x0, q, options()), n);
        }
        std::printf("\n");
    }
}

int main(int argc, char** argv) {
    const int part = argc > 1 ? std::atoi(argv[1]) : 0;
    if (part == 0 || part == 1) part1();
    if (part == 0 || part == 2) part2();
    if (part == 0 || part == 3) part3();
    return 0;
}

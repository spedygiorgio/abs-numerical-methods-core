// benchmark_nonlinear.cpp - the experiments of Bodon, Del Popolo, Luksan, Spedicato
// (arXiv math/0106029) redone with nonlinear.hpp, plus the comparison with classical Newton.
//
// Part 1  the paper's tables (double precision): test function x starting point (x0, 1.1 x0,
//         10 x0, 100 x0) x method, without and with the halving line search.  Columns as in the
//         paper: best ||F||_inf, the sweep where it was found, sweeps performed, stop mark;
//         plus the costs that the paper does not report.
// Part 2  Jacobian "row by row": cost to converge when derivatives are finite differences.
//         Newton needs n^2 derivatives per step; Brown's (implicit LU) and Brent's (orthonormal
//         Huang) methods with reduced differences need n(n+1)/2 per sweep.
// Part 3  cost per iteration as n grows (multiplications and time).
//
// Usage:  ./benchmark_nonlinear            (all parts)
//         ./benchmark_nonlinear 1|2|3      (one part)
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

#include "absla/absla.hpp"

using namespace absla;
using namespace absla::nlproblems;

static const char* mark(const NonlinearResult& r) {
    switch (r.stop) {
        case NonlinearStop::Residual: return "";
        case NonlinearStop::SmallStep: return "(x)";
        case NonlinearStop::NoProgress: return "(o)";
        case NonlinearStop::MaxIterations: return "(max)";
        default: return "(brk)";
    }
}

static void part1() {
    std::printf("=== Part 1: tables of math/0106029, double precision (eps_f = 1e-15 as in the paper) ===\n");
    std::printf("%-26s %-6s %-28s %10s %5s %4s %4s %6s %9s %10s\n", "function", "start", "method", "||F||inf",
                "mark", "itF", "it", "halv", "derivs", "mult");
    std::vector<Problem> probs = {extended_rosenbrock(2), extended_rosenbrock(10), extended_rosenbrock(100),
                                  powell_singular(), brown_almost_linear(4), brown_almost_linear(20),
                                  schubert_broyden(10), schubert_broyden(50), schubert_broyden(100)};
    const NonlinearMethod methods[] = {NonlinearMethod::Huang, NonlinearMethod::ModifiedHuang,
                                       NonlinearMethod::HuangOrthonormal, NonlinearMethod::ImplicitLU,
                                       NonlinearMethod::Newton};
    for (const Problem& base : probs) {
        for (double sc : {1.0, 1.1, 10.0, 100.0}) {
            Problem P = scaled_start(base, sc);
            for (bool ls : {false, true}) {
                for (NonlinearMethod m : methods) {
                    NonlinearOptions o;
                    o.eps_f = 1e-15;
                    o.tol_x = 1e-18;
                    o.dep_tol = 1e-15;
                    o.line_search = ls;
                    NonlinearResult r = solve_nonlinear(P.sys, P.x0, m, o);
                    // as in the paper, the line-search rows are printed only when they matter
                    if (ls && r.stats.halvings == 0) continue;
                    std::string name = std::string(to_string(m)) + (ls ? " +LS" : "");
                    char start[16];
                    std::snprintf(start, sizeof start, "%gx0", sc);
                    std::printf("%-26s %-6s %-28s %10.2e %5s %4d %4d %6d %9lld %10lld\n", P.name.c_str(), start,
                                name.c_str(), r.fnorm, mark(r), r.best_iteration, r.stats.iterations,
                                r.stats.halvings, r.stats.partial_derivatives, r.stats.multiplications);
                }
            }
        }
        std::printf("\n");
    }
}

static void part2() {
    std::printf("=== Part 2: finite-difference Jacobian, cost to reach ||F||inf <= 1e-10 ===\n");
    std::printf("%-26s %-34s %4s %10s %12s %10s\n", "function", "method / derivatives", "it", "derivs",
                "f_i evals", "derivs/it");
    struct Run { NonlinearMethod m; Derivatives d; const char* label; };
    const Run runs[] = {
        {NonlinearMethod::Newton, Derivatives::FiniteDifference, "Newton, FD"},
        {NonlinearMethod::ImplicitLU, Derivatives::FiniteDifference, "implicit LU, full FD"},
        {NonlinearMethod::ImplicitLU, Derivatives::ReducedFiniteDifference, "implicit LU (Brown), reduced FD"},
        {NonlinearMethod::HuangOrthonormal, Derivatives::ReducedFiniteDifference, "orthonormal Huang (Brent), red. FD"},
    };
    for (const Problem& P : {schubert_broyden(50), schubert_broyden(200), brown_almost_linear(20),
                             extended_rosenbrock(100)}) {
        for (const Run& R : runs) {
            NonlinearOptions o;
            o.eps_f = 1e-10;
            o.derivatives = R.d;
            o.line_search = true;
            NonlinearResult r = solve_nonlinear(P.sys, P.x0, R.m, o);
            std::printf("%-26s %-34s %4d %10lld %12lld %10lld %s\n", P.name.c_str(), R.label, r.stats.iterations,
                        r.stats.partial_derivatives, r.stats.component_evals,
                        r.stats.iterations ? r.stats.partial_derivatives / r.stats.iterations : 0, mark(r));
        }
        std::printf("\n");
    }
}

static void part3() {
    std::printf("=== Part 3: cost per iteration vs n (Schubert Broyden, analytic gradients) ===\n");
    std::printf("%6s %-28s %4s %14s %12s %12s\n", "n", "method", "it", "mult/it", "mult/n^3", "ms/it");
    for (std::size_t n : {50, 100, 200, 400}) {
        Problem P = schubert_broyden(n);
        for (NonlinearMethod m : {NonlinearMethod::Huang, NonlinearMethod::ModifiedHuang,
                                  NonlinearMethod::HuangOrthonormal, NonlinearMethod::ImplicitLU,
                                  NonlinearMethod::Newton}) {
            NonlinearOptions o;
            o.eps_f = 1e-12;
            NonlinearResult r = solve_nonlinear(P.sys, P.x0, m, o);
            double per = double(r.stats.multiplications) / r.stats.iterations;
            std::printf("%6zu %-28s %4d %14.3e %12.3f %12.3f\n", n, to_string(m), r.stats.iterations, per,
                        per / (double(n) * n * n), 1e3 * r.stats.seconds / r.stats.iterations);
        }
    }
}

int main(int argc, char** argv) {
    int part = argc > 1 ? std::atoi(argv[1]) : 0;
    if (part == 0 || part == 1) part1();
    if (part == 0 || part == 2) part2();
    if (part == 0 || part == 3) part3();
    return 0;
}

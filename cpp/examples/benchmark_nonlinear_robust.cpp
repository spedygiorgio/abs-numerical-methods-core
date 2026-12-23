// benchmark_nonlinear_robust.cpp - robustness of the nonlinear solvers, and the discretized methods.
//
// Part 1  the MINPACK experiment: 20 problems from x0, 10 x0, 100 x0 (56 runs), equations as given
//         and in reversed order.  Problems solved by the pure method, by the halving line search of
//         math/0106029, and by solve_nonlinear_robust with its options switched on one at a time.
// Part 2  the same methods from 600 RANDOM starting points, equations as given and shuffled.  Part 1
//         has few runs: differences of two or three problems mean nothing there.  The defaults of
//         RobustOptions were chosen on another sample (seed 1); the table uses seed 2.
// Part 3  discretized methods N4-N6: cost in evaluations of F, rules for the step h, values of f in
//         single precision.
//
// Part 4  the quasi-Newton methods N8-N11 and Broyden's, with and without safeguards, from the 600 points of part 2.
//
//   benchmark_nonlinear_robust [part]        part = 1, 2, 3 or 4; default: all
//   benchmark_nonlinear_robust starts        prints the starting points of part 2, one per line, for
//                                            examples/compare_minpack.py (same points for MINPACK)
//
// "F-equiv" = (component evaluations + scalar derivatives) / n: the work on the function, measured
// in evaluations of the whole F, when a derivative costs as much as a component.
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <random>
#include <string>
#include <vector>

#include "absla/absla.hpp"

using namespace absla;
using namespace absla::nlproblems;

static double fequiv(const NonlinearResult& r, std::size_t n) {
    return double(r.stats.component_evals + r.stats.partial_derivatives) / double(n);
}

// One way of solving a problem, with its name.
struct Solver {
    std::string name;
    std::function<NonlinearResult(const Problem&)> run;
};

static std::vector<Solver> solvers(NonlinearMethod m) {
    NonlinearOptions o; o.eps_f = 1e-10; o.max_iter = 200;
    NonlinearOptions halving = o; halving.line_search = true;
    std::vector<Solver> v;
    v.push_back({"pure method", [=](const Problem& P) { return solve_nonlinear(P.sys, P.x0, m, o); }});
    v.push_back({"+ halving line search", [=](const Problem& P) { return solve_nonlinear(P.sys, P.x0, m, halving); }});
    auto robust = [&](const std::string& name, RobustOptions ro) {
        v.push_back({name, [=](const Problem& P) -> NonlinearResult { return solve_nonlinear_robust(P.sys, P.x0, m, ro, o); }});
    };
    RobustOptions ro;
    if (m == NonlinearMethod::Newton) {
        ro.fallback = false; robust("damped (Armijo)", ro);
        ro.fallback = true;  robust("damped, LM fallback", ro);
        return v;
    }
    ro.order = EquationOrder::Natural;
    ro.damping = Damping::Sweep;      ro.fallback = false; robust("damped sweep only", ro);
    ro.fallback = true;                                    robust("damped sweep, LM", ro);
    ro.damping = Damping::FrozenRows;                      robust("frozen rows, LM", ro);
    ro.order = EquationOrder::LinearFirst;                 robust("  + linear first", ro);
    ro.order = EquationOrder::ByNonlinearity;              robust("  + by nonlinearity (default)", ro);
    return v;
}

static const NonlinearMethod methods[] = {NonlinearMethod::ModifiedHuang, NonlinearMethod::ImplicitLU,
                                          NonlinearMethod::Newton};

// Runs every solver on pairs of problems (given order, other order) and prints the table.
static void table(const std::vector<Problem>& given, const std::vector<Problem>& other, const char* other_name) {
    std::printf("%-22s %-30s %8s %9s %18s\n", "method", "globalisation", "given", other_name, "F-equiv (common)");
    for (NonlinearMethod m : methods) {
        const std::vector<Solver> S = solvers(m);
        std::vector<std::vector<double>> work(S.size(), std::vector<double>(given.size(), -1.0));
        std::vector<int> a(S.size(), 0), b(S.size(), 0);
        for (std::size_t k = 0; k < S.size(); ++k)
            for (std::size_t p = 0; p < given.size(); ++p) {
                const NonlinearResult r = S[k].run(given[p]);
                if (r.converged) { ++a[k]; work[k][p] = fequiv(r, given[p].sys.n); }
                b[k] += S[k].run(other[p]).converged;
            }
        // Work is compared on the runs that every variant of this method solved.  The median is
        // used because a few runs are a hundred times longer than the others.
        std::size_t common = 0;
        std::vector<std::vector<double>> w(S.size());
        for (std::size_t p = 0; p < given.size(); ++p) {
            bool every = true;
            for (std::size_t k = 0; k < S.size(); ++k) every = every && work[k][p] >= 0;
            common += every;
            for (std::size_t k = 0; every && k < S.size(); ++k) w[k].push_back(work[k][p]);
        }
        for (std::size_t k = 0; k < S.size(); ++k) {
            std::nth_element(w[k].begin(), w[k].begin() + std::ptrdiff_t(w[k].size() / 2), w[k].end());
            std::printf("%-22s %-30s %8d %9d %12.1f median\n", to_string(m), S[k].name.c_str(), a[k], b[k], w[k][w[k].size() / 2]);
        }
        std::printf("%-22s (of %zu runs; work on the %zu solved by all the variants)\n\n", "", given.size(), common);
    }
}

static Problem reversed(Problem P) {
    std::vector<std::size_t> p(P.sys.n);
    for (std::size_t i = 0; i < p.size(); ++i) p[i] = p.size() - 1 - i;
    P.sys = permuted_system(P.sys, p);
    return P;
}

static void part1() {
    std::printf("=== Part 1: MINPACK problems from x0, 10 x0, 100 x0; ||F||_inf <= 1e-10, at most 200 iterations ===\n");
    std::vector<Problem> given, other;
    for (const Problem& P : minpack_collection())
        for (double s : {1.0, 10.0, 100.0}) {
            if (s > 1 && detail_nl::inf_norm(P.x0) == 0.0) continue;  // Watson starts at 0
            given.push_back(scaled_start(P, s));
            other.push_back(reversed(given.back()));
        }
    table(given, other, "reversed");
}

// 10 random points in boxes of half-width 1, 5 and 25 (times max(1, |x0_j|)) around x0.  Only the raw
// output of the generator is used: it is the same with every compiler.
static std::vector<Problem> random_starts(std::vector<Problem>& shuffled) {
    std::mt19937 g(2);
    std::vector<Problem> v;
    for (const Problem& P : minpack_collection())
        for (double radius : {1.0, 5.0, 25.0})
            for (int k = 0; k < 10; ++k) {
                Problem Q = P;
                for (double& x : Q.x0) x += radius * std::max(1.0, std::fabs(x)) * (2.0 * double(g()) / 4294967296.0 - 1.0);
                v.push_back(Q);
                std::vector<std::size_t> p(Q.sys.n);
                for (std::size_t i = 0; i < p.size(); ++i) p[i] = i;
                for (std::size_t i = p.size(); i > 1; --i) std::swap(p[i - 1], p[g() % i]);
                Q.sys = permuted_system(Q.sys, p);
                shuffled.push_back(Q);
            }
    return v;
}

static void part2() {
    std::printf("=== Part 2: 20 problems x 30 random starting points ===\n");
    std::vector<Problem> shuffled;
    const std::vector<Problem> given = random_starts(shuffled);
    table(given, shuffled, "shuffled");
}

static void line(const char* name, const std::string& what, const NonlinearResult& r, std::size_t n) {
    std::printf("%-26s %-34s %4d %5s %9.1f %11.2e\n", name, what.c_str(), r.stats.iterations, r.converged ? "yes" : "NO",
                fequiv(r, n) - double(r.stats.partial_derivatives) / double(n), r.fnorm);
}

static void part3() {
    // Here every derivative IS a difference and is already counted among the evaluations.
    std::printf("=== Part 3: discretized methods; work = evaluations of F ===\n");
    std::printf("%-26s %-34s %4s %5s %9s %11s\n", "problem", "method", "it", "conv", "F evals", "||F||");
    NonlinearOptions o; o.eps_f = 1e-10; o.line_search = true;
    const std::pair<DifferenceChoice, const char*> choices[] = {{DifferenceChoice::ImplicitLU, "N5 implicit LU"},
                                                                {DifferenceChoice::Householder, "N4 Householder"},
                                                                {DifferenceChoice::Projection, "N5 projection"}};
    for (const Problem& P : {broyden_tridiagonal(50), broyden_banded(50), discrete_integral(50), brown_almost_linear(20),
                             trigonometric(10)}) {
        NonlinearOptions fd = o; fd.derivatives = Derivatives::FiniteDifference;
        line(P.name.c_str(), "Newton, finite differences", solve_nonlinear(P.sys, P.x0, NonlinearMethod::Newton, fd), P.sys.n);
        for (const auto& c : choices)
            for (int t : {0, 1, 3}) {
                DifferenceOptions d; d.choice = c.first; d.extra_steps = t;
                line(P.name.c_str(), std::string(c.second) + ", t = " + std::to_string(t), solve_difference_abs(P.sys, P.x0, d, o), P.sys.n);
            }
        std::printf("\n");
    }
    std::printf("Rules for the step h, implicit LU, t = 0\n");
    for (const Problem& P : {broyden_tridiagonal(50), broyden_banded(50), trigonometric(10)})
        for (auto s : {std::make_pair(DifferenceStep::Fixed, "h = sqrt(eps)"), std::make_pair(DifferenceStep::Residual, "h = ||F||"),
                       std::make_pair(DifferenceStep::PreviousStep, "h = ||x_i - x_{i-1}||^2")}) {
            DifferenceOptions d; d.step = s.first;
            line(P.name.c_str(), s.second, solve_difference_abs(P.sys, P.x0, d, o), P.sys.n);
        }
    std::printf("\nValues of f in single precision (goal ||F|| <= 5e-6)\n");
    o.eps_f = 5e-6;
    for (Problem P : {broyden_tridiagonal(50), broyden_banded(50), trigonometric(10)}) {
        P.sys.f = [f = P.sys.f](std::size_t i, const Vector& x) { return double(static_cast<float>(f(i, x))); };
        NonlinearOptions fd = o; fd.derivatives = Derivatives::FiniteDifference;
        line(P.name.c_str(), "Newton, h = sqrt(eps)", solve_nonlinear(P.sys, P.x0, NonlinearMethod::Newton, fd), P.sys.n);
        for (auto s : {std::make_pair(DifferenceStep::Fixed, "h = sqrt(eps)"), std::make_pair(DifferenceStep::Residual, "h = ||F||")}) {
            DifferenceOptions d; d.step = s.first;
            line(P.name.c_str(), s.second, solve_difference_abs(P.sys, P.x0, d, o), P.sys.n);
        }
        DifferenceOptions d; d.noise = 6e-8;
        line(P.name.c_str(), "h = sqrt(noise), noise = 6e-8", solve_difference_abs(P.sys, P.x0, d, o), P.sys.n);
    }
}

// The quasi-Newton methods.  For each: problems solved in the two orders, then work and number of Jacobians, median on
// the problems solved by all the variants of the same method.
static void part4() {
    std::printf("=== Part 4: quasi-Newton methods from the points of part 2 ===\n");
    std::printf("%-26s %-24s %8s %9s %10s %10s\n", "method", "safeguards", "given", "shuffled", "F-equiv", "Jacobians");
    std::vector<Problem> shuffled;
    const std::vector<Problem> given = random_starts(shuffled);
    NonlinearOptions o; o.eps_f = 1e-10; o.max_iter = 200;
    const std::pair<const char*, QuasiNewtonOptions> forms[] = {
        {"N8  (inverse)", {QuasiNewtonForm::InverseN8, 1, true, false}}, {"N10 (inverse, 2 sweeps)", {QuasiNewtonForm::InverseN8, 2, true, false}},
        {"N9  (QR, Huang)", {QuasiNewtonForm::QRN9, 1, true, false}},    {"N11 (QR, 2 sweeps)", {QuasiNewtonForm::QRN9, 2, true, false}},
        {"Broyden (QR)", {QuasiNewtonForm::QRN9, 1, false, false}}};
    for (const auto& form : forms) {
        std::vector<std::pair<std::string, std::function<NonlinearResult(const Problem&)>>> S;
        const QuasiNewtonOptions qo = form.second;
        S.push_back({"none", [=](const Problem& P) { return solve_quasi_newton(P.sys, P.x0, qo, o); }});
        auto guarded = [&](const char* name, QuasiNewtonSafeguards g) {
            S.push_back({name, [=](const Problem& P) -> NonlinearResult { return solve_quasi_newton_robust(P.sys, P.x0, qo, g, o); }});
        };
        QuasiNewtonSafeguards g;
        g.common.order = EquationOrder::Natural;
        g.poor_steps = 0;       guarded("damping, new Jacobian", g);
        g.poor_steps = 2;       guarded("  + poor steps", g);
        if (qo.moving) {
            g.common.order = EquationOrder::ByNonlinearity;
            guarded("  + order (default)", g);
        }
        std::vector<std::vector<double>> F(S.size()), J(S.size());
        std::vector<int> a(S.size(), 0), b(S.size(), 0);
        for (std::size_t p = 0; p < given.size(); ++p) {
            std::vector<NonlinearResult> r;
            bool all = true;
            for (std::size_t k = 0; k < S.size(); ++k) {
                r.push_back(S[k].second(given[p]));
                a[k] += r[k].converged;
                b[k] += S[k].second(shuffled[p]).converged;
                all = all && r[k].converged;
            }
            const double n = double(given[p].sys.n);
            for (std::size_t k = 0; all && k < S.size(); ++k)
                F[k].push_back(fequiv(r[k], given[p].sys.n)), J[k].push_back(double(r[k].stats.partial_derivatives) / (n * n));
        }
        auto median = [](std::vector<double>& v) {
            if (v.empty()) return 0.0;
            std::nth_element(v.begin(), v.begin() + std::ptrdiff_t(v.size() / 2), v.end());
            return v[v.size() / 2];
        };
        for (std::size_t k = 0; k < S.size(); ++k)
            std::printf("%-26s %-24s %8d %9d %10.1f %10.1f\n", k ? "" : form.first, S[k].first.c_str(), a[k], b[k], median(F[k]), median(J[k]));
    }
    std::printf("(of %zu runs)\n", given.size());
}

int main(int argc, char** argv) {
    const std::string arg = argc > 1 ? argv[1] : "";
    if (arg == "starts") {
        std::vector<Problem> unused;
        for (const Problem& P : random_starts(unused)) {
            for (double x : P.x0) std::printf("%.17g ", x);
            std::printf("\n");
        }
        return 0;
    }
    const int part = std::atoi(arg.c_str());
    if (part == 0 || part == 1) part1();
    if (part == 0 || part == 2) part2();
    if (part == 0 || part == 3) part3();
    if (part == 0 || part == 4) part4();
    return 0;
}

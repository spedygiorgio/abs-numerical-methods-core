// benchmark_large_ls.cpp - the experiments of Bodon, Luksan and Spedicato (report DMSIA 27/2001) done again.
//
//     benchmark_large_ls [n]          n = number of variables, 100 by default (the report has 100 and 200)
//
// The 62 problems of large_ls_problems.hpp are solved with
//   * the methods of the report, written here as it describes them: the sweep of Spedicato and Huang by the
//     Huang algorithm (nlls_huang) or by implicit QR (nlls_iqr), with one pass of classical Gram-Schmidt, and
//     HALVING of the step when F does not decrease.  Gauss-Newton with the same rule is added for comparison;
//   * our solvers, damped as in Levenberg-Marquardt (nonlinear_least_squares.hpp).
//
// Rules of the report: at most 100 iterations, 10 halvings, 20 iterations without a decrease of F, tolerance
// 1e-16 for dependent columns; success if F <= 1e-8 or ||J^T f|| <= 1e-8.  An iteration that ends in a value that
// is not a number stops the method.  "Solved" for our methods is their own `converged`, which is stricter.
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>

#include "absla/absla.hpp"

using namespace absla;

enum class Direct { Huang, ImplicitQr, GaussNewton };

// One iteration of the report from x (fx = f(x)); returns the new point.  f is evaluated after each of the n steps.
static Vector report_sweep(const LeastSquaresProblem& P, const Vector& x, const Vector& fx, Direct method, long long& f_evals) {
    const std::size_t m = P.m, n = P.n;
    std::vector<Vector> V, S, L;       // orthogonal vectors; search vectors (implicit QR); rows V^T a_k (Huang)
    Vector delta, c, y = x, f = fx, a(m), e(n, 0.0);
    std::vector<std::size_t> used;     // the columns that are not dependent
    for (std::size_t k = 0; k < n; ++k) {
        e[k] = 1.0;
        P.jvp(method == Direct::GaussNewton ? x : y, e, a);      // column k, at the newest point or at x
        e[k] = 0.0;
        // v = a_k minus its projection on the previous vectors, all the coefficients computed from a_k.
        Vector v = a, p(n, 0.0), l(V.size());
        p[k] = 1.0;
        for (std::size_t j = 0; j < V.size(); ++j) l[j] = dot(V[j], a);
        for (std::size_t j = 0; j < V.size(); ++j) {
            const double q = l[j] / delta[j];
            for (std::size_t i = 0; i < m; ++i) v[i] -= q * V[j][i];
            if (method != Direct::Huang) for (std::size_t i = 0; i < k; ++i) p[i] -= q * S[j][i];
        }
        const double d = method == Direct::Huang ? dot(v, a) : dot(v, v);     // equal in exact arithmetic
        if (std::fabs(d) <= 1e-16) continue;                                 // dependent column: y does not move
        const double g = dot(v, f);
        if (method == Direct::Huang) {
            // The triangular system for the whole step from x is solved again at each k.
            used.push_back(k);
            l.push_back(d);
            L.push_back(l);
            c.push_back(-g);
            Vector t = c;
            for (std::size_t q = t.size(); q-- > 0;) {
                t[q] /= L[q][q];
                for (std::size_t j = 0; j < q; ++j) t[j] -= L[q][j] * t[q];
            }
            y = x;
            for (std::size_t q = 0; q < t.size(); ++q) y[used[q]] += t[q];
        } else {
            for (std::size_t i = 0; i <= k; ++i) y[i] -= g / d * p[i];
            S.push_back(p);
        }
        V.push_back(v);
        delta.push_back(d);
        if (method == Direct::GaussNewton) continue;             // f stays at x: v is orthogonal to the changes
        P.f(y, f);
        ++f_evals;
    }
    return y;
}

struct Outcome { bool solved = false; int iterations = 0; long long f_evals = 0; double F = 0.0; const char* why = ""; };

static Outcome report_method(const LeastSquaresProblem& P, Vector x, Direct method) {
    Outcome r;
    Vector f(P.m), fy(P.m), g(P.m), e(P.n, 0.0);
    P.f(x, f);
    r.f_evals = 1;
    r.F = dot(f, f);                                            // the smallest value found
    double F = r.F;
    int without_decrease = 0;
    r.why = "100 iterations";
    while (r.iterations < 100) {
        ++r.iterations;
        Vector y = report_sweep(P, x, f, method, r.f_evals);
        P.f(y, fy);
        ++r.f_evals;
        double Fy = dot(fy, fy);
        if (std::isnan(Fy)) { r.why = "not a number"; return r; }
        for (int h = 0; h < 10 && !(Fy < F); ++h) {
            for (std::size_t i = 0; i < x.size(); ++i) y[i] = 0.5 * (y[i] + x[i]);
            P.f(y, fy);
            ++r.f_evals;
            Fy = dot(fy, fy);
        }
        if (!(Fy < F) && ++without_decrease == 20) { r.why = "no decrease"; return r; }
        double step = 0.0, size = 0.0;
        for (std::size_t i = 0; i < x.size(); ++i) step = std::max(step, std::fabs(y[i] - x[i])), size = std::max(size, std::fabs(x[i]));
        x = y; f = fy; F = Fy;
        r.F = std::min(r.F, F);
        if (F <= 1e-8) { r.solved = true; r.why = "F"; return r; }
        double gradient = 0.0;
        for (std::size_t k = 0; k < P.n; ++k) {
            e[k] = 1.0;
            P.jvp(x, e, g);
            e[k] = 0.0;
            const double t = dot(g, f);
            gradient += t * t;
        }
        if (std::sqrt(gradient) <= 1e-8) { r.solved = true; r.why = "gradient"; return r; }
        if (step <= 1e-14 * size) { r.why = "small step"; return r; }
    }
    return r;
}

int main(int argc, char** argv) {
    const std::size_t n = argc > 1 ? static_cast<std::size_t>(std::atoi(argv[1])) : 100;
    const char* names[] = {"Huang", "implicit QR", "Gauss-Newton", "Lev.-Marq.", "ABS predicted", "ABS columns"};
    std::printf("n = %zu.  iterations / smallest F; '*' = not solved.  First three: halving, as in DMSIA 27/2001; last three: damping\n", n);
    std::printf("%2s %-28s", "", "problem");
    for (const char* s : names) std::printf(" %15s", s);
    std::printf("\n");
    int solved[6] = {};
    long long iterations[6] = {}, f_evals[6] = {};
    for (int k = 1; k <= 62; ++k) {
        const auto P = nlsproblems::large_problem(k, n);
        std::printf("%2d %-28s", k, P.name.c_str());
        for (int q = 0; q < 6; ++q) {
            Outcome r;
            if (q < 3) {
                r = report_method(P.prob, P.x0, static_cast<Direct>(q));
            } else {
                NonlinearLsOptions o;
                o.sweep = q == 3 ? LsSweep::Frozen : q == 4 ? LsSweep::Predicted : LsSweep::Columns;
                o.max_iter = 300;
                const auto s = solve_nonlinear_least_squares(P.prob, P.x0, o);
                r.solved = s.converged, r.iterations = s.stats.sweeps, r.f_evals = s.stats.f_evals, r.F = s.F;
            }
            solved[q] += r.solved;
            iterations[q] += r.iterations;
            f_evals[q] += r.f_evals;
            std::printf(" %4d/%8.1e%s ", r.iterations, r.F, r.solved ? " " : "*");
        }
        std::printf("\n");
    }
    const auto line = [](const char* s, auto* v) {
        std::printf("%-31s", s);
        for (int q = 0; q < 6; ++q) std::printf(" %15lld", static_cast<long long>(v[q]));
        std::printf("\n");
    };
    line("solved, of 62", solved);
    line("iterations, all problems", iterations);
    line("evaluations of f, all problems", f_evals);
    return 0;
}

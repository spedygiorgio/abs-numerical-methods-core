// test_nonlinear_quasi_newton.cpp - the safeguarded quasi-Newton methods (nonlinear_quasi_newton.hpp).
#include "absla/absla.hpp"
#include "testing.hpp"

using namespace absla;
using namespace absla::nlproblems;
using namespace testing;

namespace {

const QuasiNewtonOptions forms[] = {{QuasiNewtonForm::InverseN8, 1, true, false},
                                    {QuasiNewtonForm::InverseN8, 2, true, false},
                                    {QuasiNewtonForm::QRN9, 1, true, false},
                                    {QuasiNewtonForm::QRN9, 2, true, false},
                                    {QuasiNewtonForm::GeneralN7, 1, true, false},
                                    {QuasiNewtonForm::QRN9, 1, false, false}};
const char* const names[] = {"N8", "N10", "N9", "N11", "N7", "Broyden"};

double norm2(const NonlinearSystem& sys, const Vector& x) {
    Vector F(sys.n);
    for (std::size_t i = 0; i < sys.n; ++i) F[i] = sys.f(i, x);
    return norm(F);
}

// Near a solution every step is accepted as it is: the iterates are those of the method without safeguards.
void test_same_as_unguarded() {
    const Problem P = broyden_tridiagonal(12);
    NonlinearOptions o;
    o.eps_f = 1e-11;
    QuasiNewtonSafeguards g;
    g.common.order = EquationOrder::Natural;
    g.poor_steps = 0;
    for (std::size_t k = 0; k < std::size(forms); ++k) {
        const NonlinearResult a = solve_quasi_newton(P.sys, P.x0, forms[k], o);
        const QuasiNewtonResult b = solve_quasi_newton_robust(P.sys, P.x0, forms[k], g, o);
        bool same = a.history.size() == b.history.size();   // up to the rounding of x + (y - x)
        for (std::size_t i = 0; same && i < a.history.size(); ++i)
            same = std::fabs(a.history[i] - b.history[i]) <= 1e-13 * a.history[0];
        check(a.converged && b.converged && same && b.jacobians == 1 && b.damped_iterations == 0,
              std::string(names[k]) + ": same iterates as without safeguards near a solution");
    }
}

// From poor starting points: ||F|| never increases, and the answers called solutions are solutions.
void test_hard_starts() {
    NonlinearOptions o;
    o.eps_f = 1e-10;
    o.max_iter = 200;
    for (std::size_t k = 0; k < std::size(forms); ++k) {
        int plain = 0, guarded = 0, runs = 0;
        bool monotone = true, honest = true;
        for (const Problem& P0 : minpack_collection())
            for (double s : {1.0, 10.0, 100.0}) {
                const Problem P = scaled_start(P0, s);
                ++runs;
                plain += solve_quasi_newton(P.sys, P.x0, forms[k], o).converged;
                const QuasiNewtonResult r = solve_quasi_newton_robust(P.sys, P.x0, forms[k], {}, o, true);
                guarded += r.converged;
                for (std::size_t i = 1; i < r.iterates.size(); ++i)
                    monotone = monotone && norm2(P.sys, r.iterates[i]) <= norm2(P.sys, r.iterates[i - 1]) * (1 + 1e-12);
                if (r.converged)
                    for (std::size_t i = 0; i < P.sys.n; ++i) honest = honest && std::fabs(P.sys.f(i, r.x)) <= o.eps_f;
            }
        check(guarded >= plain + 5 && monotone && honest,
              std::string(names[k]) + ": solved " + std::to_string(plain) + " -> " + std::to_string(guarded) + " of " + std::to_string(runs));
    }
}

// The Jacobian at the start is singular: N8 cannot invert it, the fallback step must leave the point.
void test_singular_start() {
    NonlinearSystem sys;                                     // x^2 + y^2 = 2,  x^2 + 0.1 x - y = 0
    sys.n = 2;
    sys.f = [](std::size_t i, const Vector& v) { return i == 0 ? v[0] * v[0] + v[1] * v[1] - 2 : v[0] * v[0] - v[1] + 0.1 * v[0]; };
    sys.grad = [](std::size_t i, const Vector& v, double* g) {
        if (i == 0) g[0] = 2 * v[0], g[1] = 2 * v[1];
        else g[0] = 2 * v[0] + 0.1, g[1] = -1;
    };
    // The determinant is -2x - 2y (2x + 0.1): zero at y = -x / (2x + 0.1).
    const double x = 0.2, y = -x / (2 * x + 0.1);
    const double start = std::max(std::fabs(sys.f(0, {x, y})), std::fabs(sys.f(1, {x, y})));
    for (std::size_t k = 0; k < std::size(forms); ++k) {
        const QuasiNewtonResult r = solve_quasi_newton_robust(sys, {x, y}, forms[k]);
        // From here the methods may slide towards a point where ||F|| has a local minimum: that is allowed.
        check(r.fallback_steps > 0 && r.fnorm < 0.75 * start && (r.converged == (r.fnorm <= 1e-12)),
              std::string(names[k]) + ": singular Jacobian at the start, " + std::to_string(r.fallback_steps) + " fallback steps");
    }
    const QuasiNewtonResult r = solve_quasi_newton_robust(sys, {0.2, 0.5}, forms[0]);
    check(r.converged, "N8: the same system from a regular point");
}

// x^2 + 1 = 0 has no solution: the answer must be "local minimum", not a false solution or an endless run.
void test_no_solution() {
    NonlinearSystem sys;
    sys.n = 1;
    sys.f = [](std::size_t, const Vector& v) { return v[0] * v[0] + 1; };
    sys.grad = [](std::size_t, const Vector& v, double* g) { g[0] = 2 * v[0]; };
    for (std::size_t k = 0; k < std::size(forms); ++k) {
        const QuasiNewtonResult r = solve_quasi_newton_robust(sys, {3.0}, forms[k]);
        check(!r.converged && std::fabs(r.x[0]) < 1e-2, std::string(names[k]) + ": no solution");
    }
}

// F that is not a number far from the solution: such points must be refused, not returned.
void test_not_a_number() {
    NonlinearSystem sys;                                     // log x = 0: the first Newton step from 5 goes below zero
    sys.n = 1;
    sys.f = [](std::size_t, const Vector& v) { return std::log(v[0]); };
    sys.grad = [](std::size_t, const Vector& v, double* g) { g[0] = 1 / v[0]; };
    for (std::size_t k = 0; k < std::size(forms); ++k) {
        const QuasiNewtonResult r = solve_quasi_newton_robust(sys, {5.0}, forms[k]);
        check(r.converged && std::fabs(r.x[0] - 1) < 1e-8, std::string(names[k]) + ": step into a region without values");
    }
}

}  // namespace

int main() {
    test_same_as_unguarded();
    test_hard_starts();
    test_singular_start();
    test_no_solution();
    test_not_a_number();
    return finish();
}

// test_nonlinear_robust.cpp - damping, order of the equations and fallback (nonlinear_robust.hpp), and
// the MINPACK collection (nonlinear_hard_problems.hpp).
//
//   1. The problems agree with an independent transcription (values from examples/compare_minpack.py).
//   2. Theory of the damped sweep: s(lambda) = lambda s_N + O(lambda^2) for every method.
//   3. A point where NO step along the segment of the full ABS sweep decreases ||F||, while the damped
//      sweep and the frozen sweep do: the reason for not using a plain line search.
//   4. ||F||_2 decreases at every iteration; near a solution the iterates are those of the pure method.
//   5. The nonlinearity measure, and independence of the order in which the equations are written.
//   6. Fallback at a singular Jacobian; report of a stationary point that is not a solution.
//   7. Damping::Sweep with reduced differences never asks for a whole gradient.
//   8. The whole collection: more problems solved than by the pure methods.
#include <algorithm>
#include <cmath>

#include "testing.hpp"
using namespace absla;
using namespace absla::nlproblems;
using namespace testing;

static Vector F_of(const NonlinearSystem& s, const Vector& x) {
    Vector r(s.n);
    for (std::size_t i = 0; i < s.n; ++i) r[i] = s.f(i, x);
    return r;
}
static std::vector<std::size_t> reversal(std::size_t n) {
    std::vector<std::size_t> p(n);
    for (std::size_t i = 0; i < n; ++i) p[i] = n - 1 - i;
    return p;
}
static bool throws(const std::function<void()>& f) {
    try { f(); } catch (const std::invalid_argument&) { return true; }
    return false;
}

int main() {
    const NonlinearMethod abs_methods[] = {NonlinearMethod::Huang, NonlinearMethod::ModifiedHuang,
                                           NonlinearMethod::HuangOrthonormal, NonlinearMethod::ImplicitLU};

    // ---- 1. the collection -----------------------------------------------------------------------
    {
        // sum f_k and sum k f_k at x0 + 0.1, printed by  compare_minpack.py --values
        const double expected[][2] = {
            {1.000000000000003e+00, -9.999999999999343e-02}, {5.723042663173728e+00, 4.385430660769450e+01},
            {1.099237608501734e+03, 1.099475217003468e+03},  {-1.395722000000000e+04, -3.087806000000000e+04},
            {-4.808345048799873e+01, -4.882806534986131e+01}, {-3.768856762337055e+01, -1.441068371739313e+02},
            {7.589671700800457e+01, 6.879522179746033e+02},  {-9.082074074074056e-02, -8.380641975308631e-01},
            {1.087646023227273e-01, 2.685886758068089e-02},  {2.360600571428567e-01, 4.759728761904738e-01},
            {1.018588103111111e+00, 5.834053786412695e+00},  {-4.059395338240001e+01, -2.079395338240001e+02},
            {-3.605999997789258e+02, -5.423999993367781e+03}, {-6.405999999986632e+02, -1.283199999994653e+04},
            {1.656474190122312e-01, 1.116254776155041e+00},  {5.252970284912056e-01, 3.407070220839134e+00},
            {1.102987126656922e+00, 7.710936524710640e+00},  {-3.954889500000000e+06, -2.768422800000000e+07},
            {-8.900000000000004e+00, -5.300000000000002e+01}, {-4.049000000000001e+01, -2.188250000000001e+02}};
        const std::vector<Problem> all = minpack_collection();
        double worst = 0, worst_grad = 0;
        for (std::size_t p = 0; p < all.size(); ++p) {
            const std::size_t n = all[p].sys.n;
            Vector x = all[p].x0, g(n);
            for (double& v : x) v += 0.1;
            const Vector F = F_of(all[p].sys, x);
            double s = 0, sk = 0;
            for (std::size_t i = 0; i < n; ++i) { s += F[i]; sk += double(i + 1) * F[i]; }
            worst = std::max({worst, std::fabs(s / expected[p][0] - 1), std::fabs(sk / expected[p][1] - 1)});
            for (std::size_t i = 0; i < n; ++i) {  // gradients against central differences
                all[p].sys.grad(i, x, g.data());
                for (std::size_t j = 0; j < n; ++j) {
                    Vector a = x, b = x;
                    a[j] += 1e-6; b[j] -= 1e-6;
                    const double d = (all[p].sys.f(i, a) - all[p].sys.f(i, b)) / 2e-6;
                    worst_grad = std::max(worst_grad, std::fabs(d - g[j]) / (1 + std::fabs(d)));
                }
            }
        }
        check(all.size() == 20 && worst < 1e-11, "20 problems equal to the Python transcription (" + num(worst) + ")");
        check(worst_grad < 1e-6, "their gradients agree with differences (" + num(worst_grad) + ")");
    }

    // ---- 2. s(lambda) = lambda s_N + O(lambda^2) -------------------------------------------------
    {
        const Problem P = broyden_banded(8);
        Vector x = P.x0;
        for (std::size_t i = 0; i < x.size(); ++i) x[i] += 0.3 * double(i % 3);
        const Vector Fx = F_of(P.sys, x);
        NonlinearOptions o; NonlinearStats st;
        Vector newton = x;
        damped_sweep(P.sys, newton, Fx, 1.0, NonlinearMethod::Newton, o, st);
        for (NonlinearMethod m : abs_methods) {
            double e[2]; int k = 0;
            for (double lam : {1e-2, 1e-3}) {
                Vector y = x;
                damped_sweep(P.sys, y, Fx, lam, m, o, st);
                double s = 0;
                for (std::size_t i = 0; i < x.size(); ++i)
                    s = std::max(s, std::fabs((y[i] - x[i]) - lam * (newton[i] - x[i])));
                e[k++] = s;
            }
            const double q = std::log10(e[0] / e[1]);
            check(std::fabs(q - 2) < 0.1, std::string(to_string(m)) + ": distance from lambda * Newton is O(lambda^" + num(q) + ")");
        }
    }

    // ---- 3. the segment of the ABS sweep may be useless ----------------------------------------
    {
        const Problem P = trigonometric(2);
        const Vector x = {0.5, -0.4}, Fx = F_of(P.sys, x);
        const NonlinearMethod m = NonlinearMethod::ImplicitLU;
        NonlinearOptions o; NonlinearStats st;
        auto decreases = [&](const Vector& y) {  // some tau = 1, 1/2, ... reduces ||F||?
            for (double tau = 1; tau > 1e-7; tau /= 2) {
                Vector z = x;
                for (std::size_t j = 0; j < 2; ++j) z[j] += tau * (y[j] - x[j]);
                if (norm(F_of(P.sys, z)) < norm(Fx)) return true;
            }
            return false;
        };
        Vector y = x;
        damped_sweep(P.sys, y, Fx, 1.0, m, o, st);
        check(!decreases(y), "a point where the full ABS sweep is not a descent direction");
        double lam = 1;
        for (; lam > 1e-6; lam /= 2) {
            y = x;
            damped_sweep(P.sys, y, Fx, lam, m, o, st);
            if (norm(F_of(P.sys, y)) < norm(Fx)) break;
        }
        check(lam > 1e-6, "there the damped sweep decreases ||F|| (lambda = " + num(lam) + ")");
        o.row_point = RowPoint::Frozen;
        y = x;
        damped_sweep(P.sys, y, Fx, 1.0, m, o, st);
        check(decreases(y), "and so does the sweep with frozen rows");
    }

    // ---- 4. decrease; same iterates as the pure method where it works ------------------------------
    for (Damping d : {Damping::FrozenRows, Damping::Sweep}) {
        const std::string name = d == Damping::Sweep ? "Damping::Sweep" : "Damping::FrozenRows";
        RobustOptions ro; ro.damping = d;
        NonlinearOptions o; o.eps_f = 1e-10; o.max_iter = 200;
        bool monotone = true;
        for (const Problem& P : {chebyquad_system(6), wood_gradient(), trigonometric(10)}) {
            const RobustResult r = solve_nonlinear_robust(P.sys, scaled_start(P, 10).x0, NonlinearMethod::ImplicitLU, ro, o, true);
            for (std::size_t k = 1; k < r.iterates.size(); ++k)
                monotone = monotone && norm(F_of(P.sys, r.iterates[k])) < norm(F_of(P.sys, r.iterates[k - 1]));
        }
        check(monotone, name + ": ||F||_2 decreases at every iteration");
        const Problem P = broyden_tridiagonal(10);
        ro.order = EquationOrder::Natural;
        for (NonlinearMethod m : abs_methods) {
            const RobustResult a = solve_nonlinear_robust(P.sys, P.x0, m, ro, o, true);
            const NonlinearResult b = solve_nonlinear(P.sys, P.x0, m, o, true);
            bool same = a.converged && a.iterates.size() == b.iterates.size();
            for (std::size_t k = 0; same && k < a.iterates.size(); ++k) same = max_abs_diff(a.iterates[k], b.iterates[k]) == 0.0;
            check(same && a.damped_iterations == 0, name + ", " + to_string(m) + ": pure iterates when no damping is needed");
        }
    }

    // ---- 5. order of the equations ----------------------------------------------------------------
    {
        const std::size_t n = 10;
        const Problem P = brown_almost_linear(n);
        const Vector nu = equation_nonlinearity(P.sys, P.x0, F_of(P.sys, P.x0));
        check(std::all_of(nu.begin(), nu.end() - 1, [](double v) { return v == 0.0; }) && nu.back() > 0.0,
              "Brown almost linear: only the product equation is found nonlinear");
        NonlinearSystem scaled = P.sys;  // f_i multiplied by 10^(i-5)
        scaled.f = [f = P.sys.f](std::size_t i, const Vector& x) { return std::pow(10.0, double(i) - 5) * f(i, x); };
        const Vector nu2 = equation_nonlinearity(scaled, P.x0, F_of(scaled, P.x0));
        check(max_abs_diff(nu, nu2) < 1e-10, "the measure does not depend on the scale of the equations");

        const NonlinearSystem worst = permuted_system(P.sys, reversal(n));  // the product first
        NonlinearOptions o; o.eps_f = 1e-10;
        for (NonlinearMethod m : {NonlinearMethod::ModifiedHuang, NonlinearMethod::ImplicitLU}) {
            const NonlinearResult pure = solve_nonlinear(worst, P.x0, m, o);
            const RobustResult first = solve_nonlinear_robust(worst, P.x0, m, {}, o);
            const RobustResult last = solve_nonlinear_robust(P.sys, P.x0, m, {}, o);
            check(!pure.converged && first.converged && last.converged && first.order.back() == 0,
                  std::string(to_string(m)) + ": product equation first: pure method fails, reordered solves in " +
                      std::to_string(first.stats.iterations) + " iterations (" + std::to_string(last.stats.iterations) + " if already last)");
        }
        // no ties here: the result cannot depend on the order given
        const Problem T = trigonometric(6);
        const RobustResult a = solve_nonlinear_robust(T.sys, T.x0, NonlinearMethod::ModifiedHuang, {}, o);
        const RobustResult b = solve_nonlinear_robust(permuted_system(T.sys, reversal(6)), T.x0, NonlinearMethod::ModifiedHuang, {}, o);
        check(a.stats.iterations == b.stats.iterations && max_abs_diff(a.x, b.x) == 0.0, "same result for a permuted system");
        check(equation_order({0.5, 0.0, 0.1, 0.0}, EquationOrder::LinearFirst) == std::vector<std::size_t>({1, 3, 0, 2}) &&
              equation_order({0.5, 0.0, 0.1, 0.0}, EquationOrder::ByNonlinearity) == std::vector<std::size_t>({1, 3, 2, 0}),
              "the two rules on a small example");
        check(throws([&] { permuted_system(T.sys, {0, 1, 2, 3, 4, 4}); }) && throws([&] { permuted_system(T.sys, {0}); }),
              "a wrong permutation is refused");
    }

    // ---- 6. fallback and stationary points ---------------------------------------------------------
    {
        // circle and line; at (1, -1) the two gradients are parallel.  The start is 1e-14 away: exactly
        // on that point symmetry would lead to (0, 0), a stationary point that is not a solution.
        Problem P = make_problem("circle and line", {1.0, -1.0}, [](std::size_t i, const auto* x) {
            using T = std::decay_t<decltype(x[0])>;
            return i == 0 ? T(x[0] * x[0] + x[1] * x[1] - 2.0) : T(x[0] - x[1]);
        });
        for (NonlinearMethod m : {NonlinearMethod::ImplicitLU, NonlinearMethod::ModifiedHuang, NonlinearMethod::Newton}) {
            P.x0 = {1.0, -0.99999999999999};
            const RobustResult r = solve_nonlinear_robust(P.sys, P.x0, m);
            check(r.converged, std::string(to_string(m)) + ": start with a singular Jacobian, " +
                                   std::to_string(r.fallback_steps) + " fallback steps");
        }
        // x^2 + 1 = 0 has no solution: ||F|| is stationary at 0
        const Problem N = make_problem("no solution", {1.0}, [](std::size_t, const auto* x) {
            using T = std::decay_t<decltype(x[0])>;
            return T(x[0] * x[0] + 1.0);
        });
        NonlinearOptions o; o.max_iter = 200;
        RobustOptions ro; ro.stationary_tol = 1e-6;
        const RobustResult r = solve_nonlinear_robust(N.sys, N.x0, NonlinearMethod::ImplicitLU, ro, o);
        check(!r.converged && std::fabs(r.x[0]) < 1e-3 && r.stop != NonlinearStop::MaxIterations,
              std::string("no solution: stops near the minimum of |f| (") + to_string(r.stop) + ")");
        ro.shrink = 1.0;
        check(throws([&] { solve_nonlinear_robust(N.sys, N.x0, NonlinearMethod::ImplicitLU, ro, o); }), "wrong options are refused");
    }

    // ---- 7. reduced differences ------------------------------------------------------------------
    {
        Problem P = scaled_start(brown_almost_linear(10), 1);
        P.sys = permuted_system(P.sys, reversal(10));
        P.sys.grad = nullptr;
        RobustOptions ro; ro.damping = Damping::Sweep; ro.order = EquationOrder::Natural;
        NonlinearOptions o; o.eps_f = 1e-10; o.derivatives = Derivatives::ReducedFiniteDifference;
        const RobustResult r = solve_nonlinear_robust(P.sys, P.x0, NonlinearMethod::ImplicitLU, ro, o);
        check(r.converged && r.damped_iterations > 0 && r.fallback_steps == 0 &&
                  r.stats.partial_derivatives <= (long long)r.sweeps * 55,
              "Damping::Sweep keeps n(n+1)/2 differences per sweep (" + std::to_string(r.sweeps) + " sweeps)");
        const RobustResult f = solve_nonlinear_robust(P.sys, P.x0, NonlinearMethod::ImplicitLU, {}, o);
        check(f.converged, "FrozenRows works without analytic gradients");
    }

    // ---- 8. the collection, x0 and 10 x0 and 100 x0, equations as given and reversed --------------
    {
        NonlinearOptions o; o.eps_f = 1e-10; o.max_iter = 200;
        for (NonlinearMethod m : {NonlinearMethod::ModifiedHuang, NonlinearMethod::ImplicitLU}) {
            int pure[2] = {0, 0}, robust[2] = {0, 0}, runs = 0;
            for (const Problem& Q : minpack_collection())
                for (double s : {1.0, 10.0, 100.0}) {
                    if (s > 1 && detail_nl::inf_norm(Q.x0) == 0.0) continue;
                    ++runs;
                    for (int rev : {0, 1}) {
                        Problem P = scaled_start(Q, s);
                        if (rev) P.sys = permuted_system(P.sys, reversal(P.sys.n));
                        pure[rev] += solve_nonlinear(P.sys, P.x0, m, o).converged;
                        robust[rev] += solve_nonlinear_robust(P.sys, P.x0, m, {}, o).converged;
                    }
                }
            // The limits leave some room for differences of rounding between compilers.
            check(robust[0] >= pure[0] + 3 && robust[1] >= pure[1] + 12 && std::abs(robust[0] - robust[1]) <= 3,
                  std::string(to_string(m)) + ": solved " + std::to_string(robust[0]) + " and " + std::to_string(robust[1]) +
                      " of " + std::to_string(runs) + ", pure method " + std::to_string(pure[0]) + " and " + std::to_string(pure[1]));
        }
    }
    return finish();
}

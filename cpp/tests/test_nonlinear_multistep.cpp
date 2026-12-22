// test_nonlinear_multistep.cpp - multistep and quasi-Newton ABS (nonlinear_multistep.hpp),
// checked against identities that must hold in exact arithmetic and against the theory in
// Galantai & Spedicato (2007), sections 5.1 and 5.3.
//
//   1. t = 0, b = 1 is the plain nonlinear ABS method (implicit LU and modified Huang).
//   2. b = n is one block: the first sweep is a Newton step and the extra sweeps are chord
//      steps, i.e. Shamanskii's method, written here independently with a dense LU.
//   3. Theorem 5: order t + 2 with t extra sweeps.
//   4. One multistep iteration costs one Jacobian whatever t is.
//   5. N7 (full sweep, Huang) and N9 (updated QR) give the same iterates.
//   6. With frozen points, the inverse and QR forms are both the classical Broyden method.
//   7. The quasi-Newton runs use one Jacobian in total and O(n^2) work per iteration.
//   8. Dependent equations are dropped from their block.
#include <cmath>

#include "testing.hpp"
using namespace absla;
using namespace absla::nlproblems;
using namespace testing;

static double gap(const NonlinearResult& a, const NonlinearResult& b, std::size_t upto) {
    double g = 0.0;
    const std::size_t m = std::min(std::min(a.iterates.size(), b.iterates.size()), upto);
    for (std::size_t k = 0; k < m; ++k)
        g = std::max(g, max_abs_diff(a.iterates[k], b.iterates[k]) / std::max(1.0, detail_nl::inf_norm(b.iterates[k])));
    return g;
}

int main() {
    NonlinearOptions few;  // a fixed small number of iterations, to compare iterates
    few.eps_f = 0;
    few.max_iter = 4;

    // ---- 1. no extra steps = plain ABS -------------------------------------------------------
    {
        Problem P = brown_almost_linear(8);
        for (BlockChoice c : {BlockChoice::ImplicitLU, BlockChoice::Huang}) {
            MultistepOptions m; m.choice = c; m.block = 1; m.extra_steps = 0;
            NonlinearResult a = solve_multistep(P.sys, P.x0, m, few, true);
            NonlinearResult b = solve_nonlinear(P.sys, P.x0, c == BlockChoice::Huang ? NonlinearMethod::ModifiedHuang
                                                                   : NonlinearMethod::ImplicitLU, few, true);
            check(a.iterates.size() >= 3 && gap(a, b, 5) < 1e-9,
                  std::string(c == BlockChoice::Huang ? "Huang" : "implicit LU") +
                  " with t = 0 equals the plain nonlinear ABS (" + num(gap(a, b, 5)) + ")");
        }
    }

    // ---- 2. one block of size n = Shamanskii's Newton -----------------------------------------
    {
        const std::size_t n = 10;
        Problem P = schubert_broyden(n);
        const int t = 2;
        Vector x = P.x0;
        std::vector<Vector> ref_it{x};
        for (int it = 0; it < 2; ++it) {
            Matrix J(n, n);
            for (std::size_t i = 0; i < n; ++i) P.sys.grad(i, x, J.row(i));
            for (int j = 0; j <= t; ++j) {
                Vector F(n);
                for (std::size_t i = 0; i < n; ++i) F[i] = P.sys.f(i, x);
                Vector d = ref::lu_solve(J, F);
                for (std::size_t i = 0; i < n; ++i) x[i] -= d[i];
            }
            ref_it.push_back(x);
        }
        for (BlockChoice c : {BlockChoice::ImplicitLU, BlockChoice::Huang}) {
            MultistepOptions m; m.choice = c; m.block = n; m.extra_steps = t;
            NonlinearOptions o = few; o.max_iter = 2;
            NonlinearResult a = solve_multistep(P.sys, P.x0, m, o, true);
            double g = 0;
            for (std::size_t k = 0; k < std::min(a.iterates.size(), ref_it.size()); ++k)
                g = std::max(g, max_abs_diff(a.iterates[k], ref_it[k]));
            check(a.iterates.size() >= 2 && g < 1e-10, "one block of size n = Shamanskii-Newton (" + num(g) + ")");
        }
    }

    // ---- 3. order of convergence t + 2 ------------------------------------------------------
    {
        // Start close to the solution and look at one major iteration: e_1 against e_0, for two
        // different e_0.  The slope of log e_1 versus log e_0 is the order.
        const std::size_t n = 10;
        Problem P = schubert_broyden(n);
        NonlinearOptions acc; acc.eps_f = 1e-15;
        const Vector xs = solve_nonlinear(P.sys, P.x0, NonlinearMethod::Newton, acc).x;
        const Vector dir = random_vector(n, 5);
        for (int t = 0; t <= 2; ++t) {
            MultistepOptions m; m.extra_steps = t;
            NonlinearOptions o; o.eps_f = 0; o.max_iter = 1;
            const double h0 = 0.1, h1 = 0.04;
            double e[2];
            int k = 0;
            for (double h : {h0, h1}) {
                Vector x0 = xs;
                for (std::size_t i = 0; i < n; ++i) x0[i] += h * dir[i];
                NonlinearResult r = solve_multistep(P.sys, x0, m, o, true);
                e[k++] = max_abs_diff(r.iterates.back(), xs);
            }
            const double q = std::log(e[0] / e[1]) / std::log(h0 / h1);
            check(std::fabs(q - (t + 2)) < 0.4, "t = " + std::to_string(t) + ": order " + num(q) +
                  ", theory " + std::to_string(t + 2));
        }
    }

    // ---- 4. derivative cost ------------------------------------------------------------------
    {
        const std::size_t n = 30;
        Problem P = schubert_broyden(n);
        MultistepOptions m; m.extra_steps = 3;
        NonlinearResult r = solve_multistep(P.sys, P.x0, m);
        check(r.converged && r.stats.gradient_rows == (long long)n * r.stats.iterations,
              "multistep: one Jacobian per major iteration (" + std::to_string(r.stats.iterations) + " iterations)");
        for (std::size_t b : {std::size_t(2), std::size_t(7), std::size_t(30)}) {
            m.block = b;
            NonlinearResult rb = solve_multistep(P.sys, P.x0, m);
            check(rb.converged, "block size " + std::to_string(b) + " converges");
        }
    }

    // ---- 5, 6. identities between quasi-Newton forms --------------------------------------
    {
        Problem P = schubert_broyden(12);
        NonlinearOptions o = few; o.max_iter = 6;
        QuasiNewtonOptions n7; n7.form = QuasiNewtonForm::GeneralN7;
        QuasiNewtonOptions n9; n9.form = QuasiNewtonForm::QRN9;
        NonlinearResult a = solve_quasi_newton(P.sys, P.x0, n7, o, true);
        NonlinearResult b = solve_quasi_newton(P.sys, P.x0, n9, o, true);
        check(a.iterates.size() >= 5 && gap(a, b, 7) < 1e-9, "N7 (Huang) = N9 iterates (" + num(gap(a, b, 7)) + ")");
        QuasiNewtonOptions bi; bi.moving = false;
        QuasiNewtonOptions bq = n9; bq.moving = false;
        NonlinearResult c = solve_quasi_newton(P.sys, P.x0, bi, o, true);
        NonlinearResult d = solve_quasi_newton(P.sys, P.x0, bq, o, true);
        check(c.iterates.size() >= 5 && gap(c, d, 7) < 1e-9, "Broyden inverse = Broyden QR iterates (" + num(gap(c, d, 7)) + ")");
    }

    // ---- 7. quasi-Newton: one Jacobian, converges, O(n^2) per iteration ----------------------
    {
        double cost[2];
        int k = 0;
        for (std::size_t n : {std::size_t(100), std::size_t(200)}) {
            Problem P = schubert_broyden(n);
            for (QuasiNewtonForm f : {QuasiNewtonForm::InverseN8, QuasiNewtonForm::QRN9}) {
                for (int sweeps : {1, 2}) {
                    QuasiNewtonOptions q; q.form = f; q.sweeps = sweeps;
                    NonlinearOptions o; o.eps_f = 1e-10;
                    NonlinearResult r = solve_quasi_newton(P.sys, P.x0, q, o);
                    check(r.converged && r.stats.gradient_rows == (long long)n,
                          std::string(f == QuasiNewtonForm::InverseN8 ? "N8/N10" : "N9/N11") + " sweeps=" +
                          std::to_string(sweeps) + " n=" + std::to_string(n) + ": converges in " +
                          std::to_string(r.stats.iterations) + " iterations with one Jacobian");
                }
            }
            // cost of the iterations after the first factorisation
            NonlinearOptions o; o.eps_f = 0; o.max_iter = 1;
            NonlinearOptions o3 = o; o3.max_iter = 3;
            const long long m1 = solve_quasi_newton(P.sys, P.x0, {}, o).stats.multiplications;
            const long long m3 = solve_quasi_newton(P.sys, P.x0, {}, o3).stats.multiplications;
            cost[k++] = double(m3 - m1) / 2;
        }
        check(cost[1] / cost[0] < 4.5, "N8: doubling n multiplies the cost per iteration by " + num(cost[1] / cost[0]) + " (O(n^2))");
    }

    // ---- 8. dependent equations inside a block ------------------------------------------------
    {
        NonlinearSystem s;
        s.n = 3;
        s.f = [](std::size_t i, const Vector& x) {
            const double f1 = x[0] + x[1] - 2.0;
            return i == 0 ? f1 : (i == 1 ? 2.0 * f1 : x[2] - x[0] * x[0]);
        };
        s.grad = [](std::size_t i, const Vector& x, double* g) {
            const double c = (i == 1) ? 2.0 : 1.0;
            g[0] = c; g[1] = c; g[2] = 0.0;
            if (i == 2) { g[0] = -2.0 * x[0]; g[1] = 0.0; g[2] = 1.0; }
        };
        for (std::size_t b : {std::size_t(1), std::size_t(2), std::size_t(3)}) {
            MultistepOptions m; m.block = b;
            NonlinearResult r = solve_multistep(s, {0.5, 0.5, 3.0}, m);
            check(r.converged && r.stats.dependent_rows >= 1, "block " + std::to_string(b) + ": dependent equation skipped");
        }
    }
    return finish();
}

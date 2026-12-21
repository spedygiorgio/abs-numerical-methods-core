// test_nonlinear.cpp - the nonlinear ABS class (nonlinear.hpp) against the theory and Newton.
//
// What is checked, and why:
//   1. Frozen rows (all rows at x_k) => one sweep is a linear ABS solve of the Newton system, so
//      the iterates must coincide with classical Newton's, for every ABS variant.
//   2. Huang, modified Huang and the orthonormal (Brent) form are the same method in exact
//      arithmetic: their iterates must agree to round-off.
//   3. On an affine system F(x) = A x - b one sweep is an exact linear solve.
//   4. Local quadratic convergence [NM87]: estimated order close to 2.
//   5. The "Gauss-Seidel" advantage: on Rosenbrock the moving rows reach the solution in ONE
//      sweep (as in the tables of math/0106029), Newton needs two steps.
//   6. Cost of the Jacobian "row by row": with reduced finite differences Brown's and Brent's
//      methods use n(n+1)/2 derivatives per sweep, Newton n^2; and the results agree with the
//      analytic-gradient runs.
//   7. Dependent rows are skipped (as in the Fortran codes): a consistent system with a
//      singular Jacobian is solved by ABS, while Newton+LU breaks down.
//   8. Behaviour of the paper's experiments: Powell singular converges (linearly) with Huang;
//      Brown almost linear n=20 converges with the halving line search.
#include <cmath>

#include "testing.hpp"
using namespace absla;
using namespace absla::nlproblems;
using namespace testing;

static double max_iterate_gap(const NonlinearResult& a, const NonlinearResult& b) {
    double g = 0.0;
    std::size_t m = std::min(a.iterates.size(), b.iterates.size());
    for (std::size_t k = 0; k < m; ++k) {
        double scale = std::max(1.0, detail_nl::inf_norm(b.iterates[k]));
        g = std::max(g, max_abs_diff(a.iterates[k], b.iterates[k]) / scale);
    }
    return g;
}

int main() {
    const NonlinearMethod abs_methods[] = {NonlinearMethod::Huang, NonlinearMethod::ModifiedHuang,
                                           NonlinearMethod::HuangOrthonormal, NonlinearMethod::ImplicitLU};

    // ---- 1. frozen rows = Newton ----------------------------------------------------------
    {
        Problem P = schubert_broyden(12);
        NonlinearOptions o; o.max_iter = 5; o.eps_f = 0;
        NonlinearResult rn = solve_nonlinear(P.sys, P.x0, NonlinearMethod::Newton, o, true);
        NonlinearOptions of = o; of.row_point = RowPoint::Frozen;
        for (NonlinearMethod m : abs_methods) {
            NonlinearResult r = solve_nonlinear(P.sys, P.x0, m, of, true);
            double gap = max_iterate_gap(r, rn);
            check(r.iterates.size() >= 4 && gap < 1e-10,
                  std::string("frozen-row ") + to_string(m) + " iterates = Newton iterates (" + num(gap) + ")");
        }
    }

    // ---- 2. the three Huang forms agree ---------------------------------------------------
    {
        Problem P = brown_almost_linear(8);
        NonlinearOptions o; o.max_iter = 6; o.eps_f = 0;
        NonlinearResult h = solve_nonlinear(P.sys, P.x0, NonlinearMethod::Huang, o, true);
        NonlinearResult mh = solve_nonlinear(P.sys, P.x0, NonlinearMethod::ModifiedHuang, o, true);
        NonlinearResult ho = solve_nonlinear(P.sys, P.x0, NonlinearMethod::HuangOrthonormal, o, true);
        check(max_iterate_gap(h, mh) < 1e-9, "Huang = modified Huang, moving rows (" + num(max_iterate_gap(h, mh)) + ")");
        check(max_iterate_gap(h, ho) < 1e-9, "Huang = orthonormal (Brent) Huang, moving rows (" + num(max_iterate_gap(h, ho)) + ")");
    }

    // ---- 3. affine system: one sweep is exact -------------------------------------------
    {
        Matrix A = well_conditioned(15, 7);
        Vector xs = random_vector(15, 8);
        Problem P = affine(A, matvec(A, xs));
        for (NonlinearMethod m : abs_methods) {
            NonlinearResult r = solve_nonlinear(P.sys, P.x0, m, {}, true);
            check(r.iterates.size() >= 2 && max_abs_diff(r.iterates[1], xs) < 1e-11,
                  std::string(to_string(m)) + ": one sweep solves an affine system exactly");
        }
    }

    // ---- 4. quadratic convergence ------------------------------------------------------
    {
        Problem P = schubert_broyden(30);
        NonlinearOptions o; o.eps_f = 1e-14;
        for (NonlinearMethod m : {NonlinearMethod::Huang, NonlinearMethod::HuangOrthonormal,
                                  NonlinearMethod::ImplicitLU, NonlinearMethod::Newton}) {
            NonlinearResult r = solve_nonlinear(P.sys, P.x0, m, o);
            // order from the last three residuals above 1e-10 (beyond that round-off dominates)
            double q = estimated_order(r.history, 1e-10);
            check(r.converged && q > 1.6, std::string(to_string(m)) + ": converges, estimated order " +
                  num(q) + " in " + std::to_string(r.stats.iterations) + " iterations");
        }
    }

    // ---- 5. Rosenbrock: one sweep vs two Newton steps ------------------------------------
    {
        Problem P = extended_rosenbrock(10);
        NonlinearResult rn = solve_nonlinear(P.sys, P.x0, NonlinearMethod::Newton);
        check(rn.converged && rn.stats.iterations == 2, "Newton: extended Rosenbrock in 2 steps");
        for (NonlinearMethod m : abs_methods) {
            NonlinearResult r = solve_nonlinear(P.sys, P.x0, m);
            check(r.converged && r.stats.iterations == 1,
                  std::string(to_string(m)) + ": extended Rosenbrock in 1 sweep (as in math/0106029)");
        }
    }

    // ---- 6. derivative counts and reduced finite differences ----------------------------
    {
        const std::size_t n = 20;
        Problem P = schubert_broyden(n);
        NonlinearOptions oa;
        NonlinearOptions ofd; ofd.derivatives = Derivatives::FiniteDifference;
        NonlinearOptions ored; ored.derivatives = Derivatives::ReducedFiniteDifference;
        NonlinearResult newton = solve_nonlinear(P.sys, P.x0, NonlinearMethod::Newton, ofd);
        check(newton.converged && newton.stats.partial_derivatives == (long long)(n * n) * newton.stats.iterations,
              "Newton (FD): n^2 = " + std::to_string(n * n) + " derivatives per iteration");
        for (NonlinearMethod m : {NonlinearMethod::ImplicitLU, NonlinearMethod::HuangOrthonormal}) {
            NonlinearResult ra = solve_nonlinear(P.sys, P.x0, m, oa);
            NonlinearResult rr = solve_nonlinear(P.sys, P.x0, m, ored);
            long long per = rr.stats.partial_derivatives / rr.stats.iterations;
            check(rr.converged && per == (long long)(n * (n + 1) / 2),
                  std::string(to_string(m)) + " (reduced FD): n(n+1)/2 = " + std::to_string(per) + " derivatives per sweep");
            check(rr.stats.iterations <= ra.stats.iterations + 1 && max_abs_diff(rr.x, ra.x) < 1e-8,
                  std::string(to_string(m)) + ": reduced FD converges like analytic (" +
                  std::to_string(rr.stats.iterations) + " vs " + std::to_string(ra.stats.iterations) + " sweeps)");
        }
        // implicit LU needs fewer multiplications than Newton's LU on the same problem
        NonlinearResult lu = solve_nonlinear(P.sys, P.x0, NonlinearMethod::ImplicitLU, oa);
        NonlinearResult nw = solve_nonlinear(P.sys, P.x0, NonlinearMethod::Newton, oa);
        double per_lu = double(lu.stats.multiplications) / lu.stats.iterations;
        double per_nw = double(nw.stats.multiplications) / nw.stats.iterations;
        check(per_lu < 1.2 * per_nw, "implicit LU sweep costs about a Newton LU step (" + num(per_lu) + " vs " + num(per_nw) + " mult.)");
    }

    // ---- 7. dependent rows ---------------------------------------------------------------
    {
        // f_1 = x_1 + x_2 - 2, f_2 = 2 f_1 (dependent everywhere), f_3 = x_3 - x_1^2.
        // (If f_1 were nonlinear, a_2(y_2) = 2 a_1(y_2) would NOT be parallel to a_1(y_1): the
        // moving rows are evaluated at different points, and the row would not be dependent.)
        NonlinearSystem s;
        s.n = 3;
        s.f = [](std::size_t i, const Vector& x) {
            double f1 = x[0] + x[1] - 2.0;
            return i == 0 ? f1 : (i == 1 ? 2.0 * f1 : x[2] - x[0] * x[0]);
        };
        s.grad = [](std::size_t i, const Vector& x, double* g) {
            double c = (i == 1) ? 2.0 : 1.0;
            g[0] = c; g[1] = c; g[2] = 0.0;
            if (i == 2) { g[0] = -2.0 * x[0]; g[1] = 0.0; g[2] = 1.0; }
        };
        Vector x0 = {0.5, 0.5, 3.0};
        for (NonlinearMethod m : abs_methods) {
            NonlinearResult r = solve_nonlinear(s, x0, m);
            check(r.converged && r.stats.dependent_rows >= 1,
                  std::string(to_string(m)) + ": singular but consistent system solved, dependent row skipped");
        }
        NonlinearResult rn = solve_nonlinear(s, x0, NonlinearMethod::Newton);
        check(!rn.converged && rn.stop == NonlinearStop::Breakdown, "Newton + LU breaks down on the singular Jacobian");
    }

    // ---- 8. the paper's harder cases -------------------------------------------------------
    {
        Problem P = powell_singular();
        NonlinearOptions o; o.eps_f = 1e-15; o.max_iter = 200;
        NonlinearResult r = solve_nonlinear(P.sys, P.x0, NonlinearMethod::ModifiedHuang, o);
        double q = estimated_order(r.history, 1e-12);
        check(r.converged && q < 1.3, "Powell singular: modified Huang converges, linearly (order " + num(q) +
              ", " + std::to_string(r.stats.iterations) + " sweeps; paper: 44)");
        Problem B = brown_almost_linear(20);
        NonlinearOptions ol; ol.line_search = true; ol.eps_f = 1e-13;
        for (NonlinearMethod m : abs_methods) {
            NonlinearResult rb = solve_nonlinear(B.sys, B.x0, m, ol);
            check(rb.converged, std::string(to_string(m)) + " + line search: Brown almost linear n=20 in " +
                  std::to_string(rb.stats.iterations) + " sweeps");
        }
    }
    return finish();
}

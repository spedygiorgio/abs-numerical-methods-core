// Tests of nonlinear_least_squares.hpp: nonlinear least squares by orthogonally scaled ABS sweeps.
//
//  1. forward_ad gives the right derivatives (against central differences).
//  2. On a LINEAR problem every variant finds the least-squares solution in one sweep.
//  3. Frozen = textbook Gauss-Newton / Levenberg-Marquardt, iterate by iterate.
//  4. The orthogonally scaled definition, run with the generic Abaffian matrix, gives "Full".
//  5. Local theory: the measured derivative of one sweep equals local_iteration_matrix(); the
//     convergence condition; a minimiser that attracts the ABS sweep and repels Gauss-Newton.
//  6. Quadratic convergence when F(x*) = 0, linear with the predicted rate when F(x*) > 0.
//  7. Cost: number of directional derivatives and evaluations per sweep.
//  8. More-Garbow-Hillstrom problems: the damped variants reach the published minima.
//  9. Dependent columns, finite differences, m < n, wrong input.
// 10. Algorithm QR-LSQ of Spedicato and Huang (1992), written as printed, gives "Columns", with the stated convergence.
// 11. The 62 problems with any n: derivatives, sizes; zero to rounding counts as solved.
#include "testing.hpp"

using namespace absla;
using namespace testing;

static const LsSweep kAll[] = {LsSweep::Frozen, LsSweep::Predicted, LsSweep::Columns, LsSweep::Refreshed, LsSweep::Full};

static NonlinearLsOptions pure(LsSweep s, int iters = 200) {
    NonlinearLsOptions o;
    o.sweep = s;
    o.globalization = LsGlobalization::None;
    o.max_iter = iters;
    o.keep_iterates = true;
    return o;
}
static Matrix jacobian(const LeastSquaresProblem& P, const Vector& x) {
    Matrix J(P.m, P.n);
    Vector c(P.m);
    for (std::size_t j = 0; j < P.n; ++j) {
        P.jvp(x, unit(P.n, j), c);
        for (std::size_t i = 0; i < P.m; ++i) J(i, j) = c[i];
    }
    return J;
}
static LeastSquaresProblem linear_problem(const Matrix& A, const Vector& b) {
    return make_least_squares_problem(A.rows, A.cols, [A, b](const auto* x, auto* r) {
        for (std::size_t i = 0; i < A.rows; ++i) {
            r[i] = -b[i];
            for (std::size_t j = 0; j < A.cols; ++j) r[i] += A(i, j) * x[j];
        }
    });
}
// One pure sweep from x, without any stopping test getting in the way.
static Vector one_sweep(const LeastSquaresProblem& P, const Vector& x, LsSweep s) {
    NonlinearLsOptions o = pure(s, 1);
    o.gtol = o.ftol = o.xtol = -1.0;
    o.eps_f = -1.0;
    return solve_nonlinear_least_squares(P, x, o).x;
}
// Largest singular value of a power K^40, to the 1/40: a simple estimate of the spectral radius.
static double spectral_radius(const Matrix& K) {
    Matrix M = K;
    double logscale = 0.0;
    int power = 1;
    for (int k = 0; k < 10; ++k) {               // repeated squaring with rescaling: K^1024
        double s = 0.0;
        for (double v : M.data) s = std::max(s, std::fabs(v));
        if (s == 0.0) return 0.0;
        for (double& v : M.data) v /= s;
        logscale += std::log(s) / power;
        M = matmul(M, M);
        power *= 2;
    }
    return std::exp(logscale + std::log(std::max(norm(M.data.data(), M.data.size()), 1e-300)) / power);
}

// One iteration of Algorithm QR-LSQ as printed in Spedicato and Huang (1992), section 2: classical Gram-Schmidt, formulas
// (2.1)-(2.3).  `orthogonality` receives the largest cosine between two vectors v (Property 2.1).
static Vector qr_lsq_iteration(const LeastSquaresProblem& P, Vector y, double* orthogonality = nullptr) {
    std::vector<Vector> p, v;
    Vector f(P.m), a(P.m);
    for (std::size_t j = 0; j < P.n; ++j) {
        P.jvp(y, unit(P.n, j), a);                         // a_j(y_j)
        Vector pj = unit(P.n, j), vj = a;
        for (std::size_t i = 0; i < j; ++i) {
            const double c = dot(v[i], a) / dot(v[i], v[i]);
            for (std::size_t k = 0; k < P.n; ++k) pj[k] -= c * p[i][k];
            for (std::size_t k = 0; k < P.m; ++k) vj[k] -= c * v[i][k];
        }
        if (orthogonality)
            for (const Vector& vi : v)
                *orthogonality = std::max(*orthogonality, std::fabs(dot(vi, vj)) / (norm(vi) * norm(vj)));
        P.f(y, f);
        const double alpha = dot(vj, f) / dot(vj, vj);
        for (std::size_t k = 0; k < P.n; ++k) y[k] -= alpha * pj[k];
        p.push_back(pj);
        v.push_back(vj);
    }
    return y;
}

int main() {
    // ---- 1. derivatives --------------------------------------------------------------------------
    {
        double worst = 0.0;
        for (auto& P : nlsproblems::more_garbow_hillstrom()) {
            const Vector x = P.x0;
            const Vector d = random_vector(P.prob.n, 11);
            Vector jd(P.prob.m), a(P.prob.m), b(P.prob.m), xp = x, xm = x;
            const double h = 1e-6;
            for (std::size_t j = 0; j < x.size(); ++j) { xp[j] += h * d[j]; xm[j] -= h * d[j]; }
            P.prob.jvp(x, d, jd);
            P.prob.f(xp, a);
            P.prob.f(xm, b);
            for (std::size_t i = 0; i < P.prob.m; ++i) a[i] = (a[i] - b[i]) / (2 * h);
            // Rounding in the differences is about eps |f| / h: allow for it where |f| >> |J d|.
            const double noise = 1e-15 * (norm(b) + 1.0) / h;
            worst = std::max(worst, max_abs_diff(a, jd) / (norm(jd) + 1e5 * noise));
        }
        check(worst < 1e-5, "forward AD = central differences on all test problems, rel. diff " + num(worst));
    }

    // ---- 2. linear problems: one sweep -------------------------------------------------------------
    {
        const Matrix A = random_matrix(20, 6, 1);
        const Vector b = random_vector(20, 2), xls = ref::qr_least_squares(A, b);
        const auto P = linear_problem(A, b);
        for (LsSweep s : kAll) {
            const Vector x = one_sweep(P, random_vector(6, 3), s);
            check(max_abs_diff(x, xls) < 1e-12, std::string("linear problem solved in one sweep: ") + to_string(s));
        }
    }

    // ---- 3. the frozen variant is Gauss-Newton and Levenberg-Marquardt ------------------------------
    {
        const auto B = nlsproblems::bard();
        const auto r = solve_nonlinear_least_squares(B.prob, B.x0, pure(LsSweep::Frozen, 5));
        Vector x = B.x0, f(B.prob.m);
        double worst = 0.0;
        for (std::size_t k = 1; k < r.iterates.size(); ++k) {
            B.prob.f(x, f);
            const Vector s = ref::qr_least_squares(jacobian(B.prob, x), f);
            for (std::size_t j = 0; j < x.size(); ++j) x[j] -= s[j];
            worst = std::max(worst, max_abs_diff(x, r.iterates[k]));
        }
        check(r.iterates.size() == 6 && worst < 1e-10, "Frozen = textbook Gauss-Newton on 5 iterates, diff " + num(worst));

        // One damped step against the augmented least-squares problem solved by Householder QR.
        NonlinearLsOptions o;
        o.sweep = LsSweep::Frozen;
        o.max_iter = 1;
        o.lambda0 = 0.5;
        const auto d = solve_nonlinear_least_squares(B.prob, B.x0, o);
        const Matrix J = jacobian(B.prob, B.x0);
        const std::size_t m = J.rows, n = J.cols;
        Matrix E(m + n, n);
        Vector g(m + n, 0.0);
        B.prob.f(B.x0, f);
        for (std::size_t i = 0; i < m; ++i) {
            g[i] = f[i];
            for (std::size_t j = 0; j < n; ++j) E(i, j) = J(i, j);
        }
        for (std::size_t j = 0; j < n; ++j) {
            double c = 0.0;
            for (std::size_t i = 0; i < m; ++i) c += J(i, j) * J(i, j);
            E(m + j, j) = std::sqrt(0.5 * c);
        }
        const Vector s = ref::qr_least_squares(E, g);
        Vector y = B.x0;
        for (std::size_t j = 0; j < n; ++j) y[j] -= s[j];
        check(max_abs_diff(y, d.x) < 1e-12, "Frozen + damping = textbook Levenberg-Marquardt step");
    }

    // ---- 4. "Full" against the definition with the dense Abaffian ------------------------------------
    {
        const auto O = nlsproblems::osborne1();
        const std::size_t n = O.prob.n, m = O.prob.m;
        Vector y = O.x0, f(m);
        Matrix H = Matrix::identity(n);
        for (std::size_t i = 0; i < n; ++i) {
            const Matrix J = jacobian(O.prob, y);
            const Vector p = matTvec(H, unit(n, i)), v = matvec(J, p), u = matTvec(J, v);   // v_i = A p_i
            O.prob.f(y, f);
            const double d = dot(u, p), alpha = dot(v, f) / d;
            for (std::size_t j = 0; j < n; ++j) y[j] -= alpha * p[j];
            const Vector Hu = matvec(H, u);
            for (std::size_t r = 0; r < n; ++r)      // H <- H - H u w^T H / (w^T H u),  w = e_i
                for (std::size_t c = 0; c < n; ++c) H(r, c) -= Hu[r] * p[c] / Hu[i];
        }
        const Vector x = one_sweep(O.prob, O.x0, LsSweep::Full);
        double e = 0.0;
        for (std::size_t j = 0; j < n; ++j) e = std::max(e, std::fabs(x[j] - y[j]) / std::fabs(y[j]));
        check(e < 1e-8, "Full = scaled ABS class with v = J(y) p and dense Abaffian, rel. diff " + num(e));
    }

    // ---- 5. local theory --------------------------------------------------------------------------
    {
        // Derivative of the map x -> sweep(x) at x* = 0, by central differences, against the formula.
        const std::size_t n = 4;
        const Matrix J = random_matrix(7, n, 5);
        Matrix S(n, n);
        const Matrix R = random_matrix(n, n, 6);
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = 0; j < n; ++j) S(i, j) = 0.5 * (R(i, j) + R(j, i));
        const auto P = nlsproblems::quadratic_residual_problem(J, S);
        for (LsSweep s : kAll) {
            const Matrix K = local_iteration_matrix(J, S, s);
            double e = 0.0;
            for (std::size_t j = 0; j < n; ++j) {
                Vector a(n, 0.0), b(n, 0.0);
                const double h = 1e-5;
                a[j] = h;
                b[j] = -h;
                const Vector ya = one_sweep(P, a, s), yb = one_sweep(P, b, s);
                for (std::size_t i = 0; i < n; ++i)
                    e = std::max(e, std::fabs((ya[i] - yb[i]) / (2 * h) - K(i, j)));
            }
            check(e < 1e-6, std::string("derivative of one sweep = theory: ") + to_string(s) + ", diff " + num(e));
        }

        // A minimiser that repels Gauss-Newton and attracts the ABS sweeps: J = I, S = 0.6 everywhere.
        // D - T has the eigenvalue 1 - 1.2 < 0, but every p_i^T S p_i = 0.6 < 1.
        const Matrix I2 = Matrix::identity(2), S2(2, 2, 0.6);
        const double gn = spectral_radius(local_iteration_matrix(I2, S2, LsSweep::Frozen));
        const double ab = spectral_radius(local_iteration_matrix(I2, S2, LsSweep::Columns));
        check(std::fabs(gn - 1.2) < 1e-2 && std::fabs(ab - 0.6) < 1e-2,
              "example: predicted rates 1.2 (Gauss-Newton) and 0.6 (ABS): " + num(gn) + ", " + num(ab));
        const auto P2 = nlsproblems::quadratic_residual_problem(I2, S2);
        const Vector x0 = {1e-3, 1e-3};
        for (LsSweep s : kAll) {
            const Vector x = solve_nonlinear_least_squares(P2, x0, pure(s, 40)).x;
            if (s == LsSweep::Frozen) check(norm(x) > 1e-2, "example: Gauss-Newton moves away from the minimiser");
            else check(norm(x) < 1e-7, std::string("example: converges to the minimiser: ") + to_string(s));
        }

        // The condition on random pairs (J, S) with J^T J + S positive definite: whenever
        // Gauss-Newton converges the Refreshed sweep does; and it does iff every diagonal test holds.
        int gn_ok = 0, abs_ok = 0, violations = 0, cond_wrong = 0, trials = 0;
        for (unsigned seed = 0; seed < 2000; ++seed) {
            const Matrix Jr = random_matrix(5, 3, 100 + seed), Rr = random_matrix(3, 3, 5000 + seed);
            Matrix Sr(3, 3);
            for (std::size_t i = 0; i < 3; ++i)
                for (std::size_t j = 0; j < 3; ++j) Sr(i, j) = 1.5 * (Rr(i, j) + Rr(j, i));
            Matrix G = matmul(transpose(Jr), Jr);
            for (std::size_t k = 0; k < 9; ++k) G.data[k] += Sr.data[k];
            const double d2 = G(0, 0) * G(1, 1) - G(0, 1) * G(0, 1);
            const double d3 = G(0, 0) * (G(1, 1) * G(2, 2) - G(1, 2) * G(2, 1)) -
                              G(0, 1) * (G(1, 0) * G(2, 2) - G(1, 2) * G(2, 0)) +
                              G(0, 2) * (G(1, 0) * G(2, 1) - G(1, 1) * G(2, 0));
            if (!(G(0, 0) > 0 && d2 > 0 && d3 > 0)) continue;       // not a proper minimiser
            ++trials;
            const double a = spectral_radius(local_iteration_matrix(Jr, Sr, LsSweep::Frozen));
            const double b = spectral_radius(local_iteration_matrix(Jr, Sr, LsSweep::Refreshed));
            const auto qr = implicit_qr_least_squares(Jr, Vector(5, 0.0));
            bool cond = true;
            for (std::size_t i = 0; i < 3; ++i) cond = cond && dot(qr.P[i], matvec(Sr, qr.P[i])) < qr.delta[i];
            gn_ok += a < 0.99;
            abs_ok += b < 0.99;
            violations += a < 0.99 && b > 1.01;
            cond_wrong += cond && b > 1.01;
        }
        check(violations == 0 && cond_wrong == 0 && trials > 200,
              "random minimisers: ABS converges wherever Gauss-Newton does and whenever the condition holds (" +
                  std::to_string(trials) + " cases)");
        check(abs_ok > gn_ok, "random minimisers attracting: Gauss-Newton " + std::to_string(gn_ok) + ", ABS " +
                                  std::to_string(abs_ok));
    }

    // ---- 6. order of convergence -------------------------------------------------------------------
    for (LsSweep s : kAll) {
        // Zero residual: Beale's problem, solution (3, 0.5).  One sweep from distance h leaves an error
        // C h^2, so a distance 10 times smaller gives an error 100 times smaller.
        const auto B = nlsproblems::beale();
        auto error_after = [&](double h) {
            const Vector x = one_sweep(B.prob, {3.0 - h, 0.5 - 0.3 * h}, s);
            return std::hypot(x[0] - 3.0, x[1] - 0.5);
        };
        const double order = std::log10(error_after(1e-3) / error_after(1e-4));
        check(std::fabs(order - 2.0) < 0.05, std::string("quadratic when F* = 0: ") + to_string(s) + ", order " + num(order));

        // Positive residual: the ratio of successive errors tends to the predicted rate.
        Matrix S(2, 2);
        S(0, 0) = 0.3; S(1, 1) = 0.2; S(0, 1) = S(1, 0) = 0.2;
        const Matrix J = random_matrix(4, 2, 21);
        const double rate = spectral_radius(local_iteration_matrix(J, S, s));
        auto o = pure(s, 30);
        o.gtol = o.ftol = 0.0;
        const auto q = solve_nonlinear_least_squares(nlsproblems::quadratic_residual_problem(J, S), {1e-2, 1e-2}, o);
        const std::size_t a = 4, b = std::min<std::size_t>(q.iterates.size() - 1, 14);
        double measured = std::pow(norm(q.iterates[b]) / norm(q.iterates[a]), 1.0 / double(b - a));
        check(rate > 0 && rate < 1 && std::fabs(measured - rate) < 0.15 * rate,
              std::string("linear when F* > 0: ") + to_string(s) + ", rate " + num(measured) + " (theory " + num(rate) + ")");
    }

    // ---- 7. cost per sweep -------------------------------------------------------------------------
    {
        const auto O = nlsproblems::osborne2();   // n = 11
        const long long n = 11, jv[] = {n, n, n, 2 * n - 1, n * n}, fe[] = {1, 1, n, n, n};
        for (int k = 0; k < 5; ++k) {
            NonlinearLsOptions o;                 // damped, so that the first sweep cannot blow up
            o.sweep = kAll[k];
            o.max_iter = 1;
            o.lambda0 = 1.0;
            const auto r = solve_nonlinear_least_squares(O.prob, O.x0, o);
            check(r.stats.jvps == jv[k] && r.stats.f_evals == fe[k] + 1,
                  std::string("cost of a sweep: ") + to_string(kAll[k]) + ", " + std::to_string(r.stats.jvps) + " derivatives");
        }
    }

    // ---- 8. More-Garbow-Hillstrom ------------------------------------------------------------------
    for (LsSweep s : kAll) {
        int solved = 0, total = 0;
        std::string missed;
        for (const auto& P : nlsproblems::more_garbow_hillstrom()) {
            NonlinearLsOptions o;
            o.sweep = s;
            o.max_iter = 1000;
            const auto r = solve_nonlinear_least_squares(P.prob, P.x0, o);
            bool ok = false;
            for (double Fs : P.minima) ok = ok || std::fabs(r.F - Fs) <= 1e-5 * Fs + 1e-16;
            ++total;
            solved += ok && r.converged;
            if (!(ok && r.converged)) missed += " " + P.name;
        }
        check(solved == total, std::string("published minima, damped ") + to_string(s) + ": " +
                                   std::to_string(solved) + "/" + std::to_string(total) + missed);
    }

    // ---- 9. special cases --------------------------------------------------------------------------
    {
        // Two parameters that only appear as a sum: J has rank 2 out of 3 everywhere.
        const auto P = make_least_squares_problem(10, 3, [](const auto* x, auto* r) {
            for (int i = 0; i < 10; ++i) {
                const double t = 0.1 * i;
                r[i] = (x[0] + x[1]) * exp(-t * x[2]) - 2.0 * std::exp(-1.5 * t);
            }
        });
        for (LsSweep s : kAll) {
            const auto r = solve_nonlinear_least_squares(P, {0.5, 0.5, 1.0}, pure(s));
            check(r.converged && r.F < 1e-25 && std::fabs(r.x[0] + r.x[1] - 2.0) < 1e-10 && r.stats.dependent_columns > 0,
                  std::string("dependent columns are skipped: ") + to_string(s));
        }
        // No derivative supplied: forward differences reach the same minimum.
        auto B = nlsproblems::bard();
        B.prob.jvp = nullptr;
        for (LsSweep s : kAll) {
            NonlinearLsOptions o;
            o.sweep = s;
            const auto r = solve_nonlinear_least_squares(B.prob, B.x0, o);
            check(r.converged && std::fabs(r.F - 8.214877e-3) < 1e-8 && r.stats.f_evals > r.stats.jvps,
                  std::string("finite differences: ") + to_string(s));
        }
        // Fewer equations than unknowns: any zero of f is a solution.
        const auto U = make_least_squares_problem(1, 2, [](const auto* x, auto* r) { r[0] = x[0] * x[0] + x[1] * x[1] - 1.0; });
        NonlinearLsOptions o;
        const auto r = solve_nonlinear_least_squares(U, {2.0, 1.0}, o);
        check(r.converged && r.F < 1e-25, "underdetermined problem: a zero is found");
        bool thrown = false;
        try { solve_nonlinear_least_squares(U, {1.0}, o); } catch (const std::invalid_argument&) { thrown = true; }
        check(thrown, "wrong size of the starting point is refused");
    }

    // ---- 10. the second-order term S (second_order) ------------------------------------------------
    {
        // The example of the header: J = I, all the elements of S 0.6; F = 1 at x = 0.
        const std::size_t n = 3;
        Matrix J(6, n), S(n, n, 0.6);
        for (std::size_t i = 0; i < n; ++i) J(i, i) = 1.0;
        const auto P = nlsproblems::quadratic_residual_problem(J, S);
        const LsSweep both[] = {LsSweep::Frozen, LsSweep::Predicted};
        for (LsSweep s : both) {
            // With B = S one sweep from distance h must end at a distance of order h^2.
            double after[2];
            for (int k = 0; k < 2; ++k) {
                const double h = k ? 1e-4 : 1e-3;
                const Vector x = {h, -0.5 * h, 0.7 * h};
                NonlinearLsStats st;
                detail_nls::Evaluator ev{P, 0.0, st, {}, {}};
                NonlinearLsOptions o = pure(s);
                detail_nls::SecondOrder so;
                so.B = S;
                so.active = so.learnt = true;
                Vector fx(P.m);
                ev.f(x, fx);
                std::vector<Vector> cache;
                const auto r = detail_nls::sweep(ev, o, x, fx, 0.0, Vector(n, 0.0), cache, &so);
                after[k] = r.corrected ? norm(r.y) : 1.0;
            }
            check(after[0] < 1e-5 && after[1] < 1e-7,
                  std::string("exact S: no linear term in the error, ") + to_string(s) + " (" + std::to_string(after[1] / 1e-8) + " h^2)");
            // S learnt during the iterations.
            NonlinearLsOptions o;
            o.sweep = s;
            const auto plain = solve_nonlinear_least_squares(P, {0.1, -0.05, 0.07}, o);
            o.second_order = true;
            const auto r = solve_nonlinear_least_squares(P, {0.1, -0.05, 0.07}, o);
            check(r.converged && std::fabs(r.F - 1.0) < 1e-10 && r.stats.corrected > 0 && 2 * r.stats.sweeps <= plain.stats.sweeps,
                  std::string("S learnt, ") + to_string(s) + ": " + std::to_string(plain.stats.sweeps) + " -> " + std::to_string(r.stats.sweeps) + " sweeps");
            // The published problems, all still solved.
            int solved = 0, total = 0, brown = 0;
            for (const auto& M : nlsproblems::more_garbow_hillstrom()) {
                o.max_iter = 1000;
                const auto q = solve_nonlinear_least_squares(M.prob, M.x0, o);
                bool ok = false;
                for (double Fs : M.minima) ok = ok || std::fabs(q.F - Fs) <= 1e-5 * Fs + 1e-16;
                ++total;
                solved += ok && q.converged;
                if (M.name.find("Dennis") != std::string::npos) brown = q.stats.sweeps;
            }
            check(solved == total && brown > 0 && brown < 80, std::string("published minima with S, ") + to_string(s) + ": " + std::to_string(solved) + "/" +
                                       std::to_string(total) + ", Brown-Dennis in " + std::to_string(brown) + " sweeps");
        }
        // The other sweeps ignore the option; without derivatives Frozen can still use it.
        NonlinearLsOptions o;
        o.second_order = true;
        o.sweep = LsSweep::Refreshed;
        check(solve_nonlinear_least_squares(P, {0.1, -0.05, 0.07}, o).stats.corrected == 0, "Refreshed ignores second_order");
        auto Q = P;
        Q.jvp = nullptr;
        o.sweep = LsSweep::Frozen;
        const auto r = solve_nonlinear_least_squares(Q, {0.1, -0.05, 0.07}, o);
        check(std::fabs(r.F - 1.0) < 1e-10 && r.stats.corrected > 0, "S learnt from finite differences");
    }
    // ---- 10. the algorithm of the 1992 paper ----------------------------------------------------------
    {
        // f_i = exp(-t_i x_0) + x_1 t_i + x_2^2 - data;  `noise` makes the residual at the minimum different from zero.
        const auto fit = [](double noise) {
            return make_least_squares_problem(12, 3, [noise](const auto* x, auto* r) {
                using std::exp;
                for (int i = 0; i < 12; ++i) {
                    const double t = 0.25 * i, data = std::exp(-1.3 * t) + 0.4 * t + 0.81 + noise * std::cos(5.0 * i);
                    r[i] = exp(x[0] * (-t)) + x[1] * t + x[2] * x[2] - data;
                }
            });
        };
        double worst = 0.0, orthogonality = 0.0;
        for (const double noise : {0.0, 0.1}) {
            const LeastSquaresProblem P = fit(noise);
            Vector x{1.0, 0.6, 1.1};
            for (int k = 0; k < 6; ++k) {
                const Vector ours = one_sweep(P, x, LsSweep::Columns);
                x = qr_lsq_iteration(P, x, &orthogonality);
                worst = std::max(worst, max_abs_diff(ours, x));
            }
        }
        check(worst < 1e-12, "QR-LSQ of Spedicato-Huang 1992 = ABS columns, iterate by iterate, " + num(worst));
        check(orthogonality < 1e-10, "  Property 2.1: orthogonal v, " + num(orthogonality));

        // Corollary 3.2: zero residual, |e_{k+1}| <= C |e_k|^2.   Corollary 3.1: small residual, |e_{k+1}| <= c |e_k| with c < 1.
        const Vector exact{1.3, 0.4, 0.9};
        const auto error = [](const Vector& a, const Vector& b) { return max_abs_diff(a, b); };
        Vector x{1.25, 0.45, 0.95};
        double C = 0.0, e = error(x, exact);
        const LeastSquaresProblem P0 = fit(0.0);
        while (e > 1e-7) {
            x = qr_lsq_iteration(P0, x);
            C = std::max(C, error(x, exact) / (e * e));
            e = error(x, exact);
        }
        // The error falls from 5e-2 to 1e-7: with linear convergence this ratio would grow to 1e6.
        check(C < 100, "  Corollary 3.2: quadratic convergence, constant " + num(C));
        const LeastSquaresProblem P1 = fit(0.1);
        Vector limit = x;
        for (int k = 0; k < 200; ++k) limit = qr_lsq_iteration(P1, limit);
        x = limit;
        for (double& t : x) t += 1e-3;
        double slowest = 0.0, last = 0.0;
        for (int k = 0; k < 6 && error(x, limit) > 1e-11; ++k) {
            const double before = error(x, limit);
            x = qr_lsq_iteration(P1, x);
            last = error(x, limit) / before;
            slowest = std::max(slowest, last);
        }
        check(slowest < 0.9 && last > 1e-4, "  Corollary 3.1: linear convergence, factor " + num(last));
    }

    // ---- 11. the problems of large_ls_problems.hpp ---------------------------------------------------
    {
        double worst = 0.0;
        bool sizes = true;
        for (int k = 1; k <= 62; ++k)
            for (std::size_t n : {10, 25}) {
                const auto P = nlsproblems::large_problem(k, n);
                sizes = sizes && P.x0.size() == P.prob.n && P.prob.n <= n && P.prob.n + 9 >= n && P.prob.m >= P.prob.n;
                const Vector d = random_vector(P.prob.n, 5);
                Vector x = P.x0, jd(P.prob.m), a(P.prob.m), b(P.prob.m);
                for (std::size_t j = 0; j < x.size(); ++j) x[j] += 0.01 * d[j];      // away from kinks at x0
                Vector xp = x, xm = x;
                const double h = 1e-6;
                for (std::size_t j = 0; j < x.size(); ++j) xp[j] += h * d[j], xm[j] -= h * d[j];
                P.prob.jvp(x, d, jd);
                P.prob.f(xp, a);
                P.prob.f(xm, b);
                const double noise = 1e-15 * (norm(b) + 1.0) / h;
                for (std::size_t i = 0; i < P.prob.m; ++i) a[i] = (a[i] - b[i]) / (2 * h);
                worst = std::max(worst, max_abs_diff(a, jd) / (norm(jd) + 1e5 * noise));
            }
        check(sizes, "62 problems: sizes");
        check(worst < 1e-5, "62 problems: derivatives, rel. diff " + num(worst));

        // The default is Levenberg-Marquardt.  On problem 5 the ABS sweeps do not arrive, from the published start.
        {
            const auto P = nlsproblems::large_problem(5, 100);
            check(NonlinearLsOptions{}.sweep == LsSweep::Frozen, "the default method is Levenberg-Marquardt");
            const auto r = solve_nonlinear_least_squares(P.prob, P.x0);
            check(r.converged && r.F < 1e-20, "default method, far start: " + P.name + ", F = " + num(r.F));
        }

        // f(x*) = 0, but with terms so large that ||f|| cannot fall below 1e-14: the end is a small step with
        // cosines made of rounding errors, and it is a success.
        for (int k : {12, 49, 52, 60}) {
            const auto P = nlsproblems::large_problem(k, 100);
            for (LsSweep s : {LsSweep::Frozen, LsSweep::Predicted}) {
                NonlinearLsOptions o;
                o.sweep = s;
                o.max_iter = 300;
                const auto r = solve_nonlinear_least_squares(P.prob, P.x0, o);
                check(r.converged && r.F < 1e-20, "zero to rounding is recognised: " + P.name + ", " + to_string(s) + ", F = " + num(r.F));
            }
        }
        // A run that ends without a solution must not be reported as solved.
        const auto P = nlsproblems::large_problem(21, 100);
        const auto r = solve_nonlinear_least_squares(P.prob, P.x0);
        check(!r.converged, "a run stopped by max_iter is not a success");
    }

    return finish();
}

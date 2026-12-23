// test_nonlinear_difference.cpp - discretized nonlinear ABS (nonlinear_difference.hpp), against
// literal transcriptions of the algorithms N4 and N5 of Galantai & Spedicato (2007), section 5.2,
// written here with full matrices, and against the theory.
//
//   1. ImplicitLU and Projection without exchanges = N5 with z = w = e_k and z = w = a_k.
//   2. ImplicitLU = N4 with Gauss matrices (Jeney's equivalence), Householder = N4 with reflections.
//   3. m(m+1)/2 differences per sweep, no gradient, m more values per extra sweep.
//   4. Order: about 2 with h <= ||F||, only 1 with a large constant h; t + 2 for N6.
//   5. An affine system is solved in one sweep, with any h.
//   6. Dependent equations and functions with noise.
#include <cmath>

#include "testing.hpp"
using namespace absla;
using namespace absla::nlproblems;
using namespace testing;

// N5 as printed: H is m x m, a has zeros in the first k-1 places.  huang_like: z = w = a, else e_k.
static void literal_n5(const NonlinearSystem& s, Vector& y, double h, bool huang_like) {
    const std::size_t m = s.n;
    Matrix H = Matrix::identity(m);
    for (std::size_t k = 0; k < m; ++k) {
        const double fk = s.f(k, y);
        Vector a(m, 0.0);
        for (std::size_t j = k; j < m; ++j) {
            Vector u = y;
            for (std::size_t i = 0; i < m; ++i) u[i] += h * H(j, i);  // H^T e_j = row j
            a[j] = (s.f(k, u) - fk) / h;
        }
        const Vector z = huang_like ? a : unit(m, k), w = z;
        const Vector p = matTvec(H, z), Hw = matTvec(H, w);
        const double za = dot(z, a), wa = dot(w, a);
        for (std::size_t i = 0; i < m; ++i) y[i] -= fk * p[i] / za;
        for (std::size_t r = 0; r < m; ++r)
            for (std::size_t c = 0; c < m; ++c) H(r, c) -= a[r] * Hw[c] / wa;
    }
}

// N4 as printed: R_{k+1} = R_k P_k with P_k^T a = s e_k; P_k is a Gauss matrix or a reflection.
static void literal_n4(const NonlinearSystem& s, Vector& y, double h, bool reflections) {
    const std::size_t m = s.n;
    Matrix R = Matrix::identity(m);
    for (std::size_t k = 0; k < m; ++k) {
        const double fk = s.f(k, y);
        Vector a(m, 0.0);
        for (std::size_t j = k; j < m; ++j) {
            Vector u = y;
            for (std::size_t i = 0; i < m; ++i) u[i] += h * R(i, j);  // column j
            a[j] = (s.f(k, u) - fk) / h;
        }
        Matrix P = Matrix::identity(m);
        double sk = a[k];
        if (reflections) {
            sk = a[k] >= 0 ? -norm(a) : norm(a);
            Vector v = a;
            v[k] -= sk;
            const double vv = dot(v, v);
            for (std::size_t r = 0; r < m; ++r)
                for (std::size_t c = 0; c < m; ++c) P(r, c) -= 2 * v[r] * v[c] / vv;
        } else {
            for (std::size_t j = k + 1; j < m; ++j) P(k, j) = -a[j] / a[k];  // upper triangular
        }
        const Vector check_s = matTvec(P, a);  // the defining property P^T a = s e_k
        for (std::size_t j = 0; j < m; ++j)
            if (std::fabs(check_s[j] - (j == k ? sk : 0.0)) > 1e-10 * (1 + norm(a))) check(false, "P^T a = s e_k");
        R = matmul(R, P);
        for (std::size_t i = 0; i < m; ++i) y[i] -= fk / sk * R(i, k);
    }
}

static Vector library_sweep(const Problem& P, Vector y, double h, DifferenceChoice c, bool pivoting) {
    DifferenceOptions d; d.choice = c; d.pivoting = pivoting;
    NonlinearOptions o; NonlinearStats st;
    detail_nl::Evaluator ev(P.sys, o, st);
    std::vector<detail_nl::StoredDirection> kept;
    if (!detail_nl::difference_sweep(ev, y, h, d, kept)) y.assign(y.size(), NAN);
    return y;
}

int main() {
    // ---- 1, 2. the literal algorithms -----------------------------------------------------------
    // A large step h makes the differences differ visibly from derivatives: only the same formulas,
    // not just the same limit, can agree.
    for (const Problem& P : {broyden_banded(8), brown_almost_linear(6), broyden_tridiagonal(9)}) {
        const double h = 1e-2;
        auto compare = [&](Vector lit, DifferenceChoice c, const std::string& what) {
            const double e = max_abs_diff(lit, library_sweep(P, P.x0, h, c, false));
            check(e < 1e-9 * (1 + norm(lit)), P.name + ": " + what + " (" + num(e) + ")");
        };
        Vector a = P.x0, b = P.x0, c = P.x0, d = P.x0;
        literal_n5(P.sys, a, h, false);
        literal_n5(P.sys, b, h, true);
        literal_n4(P.sys, c, h, false);
        literal_n4(P.sys, d, h, true);
        compare(a, DifferenceChoice::ImplicitLU, "implicit LU = N5 with z = w = e_k");
        compare(b, DifferenceChoice::Projection, "projection = N5 with z = w = a_k");
        compare(c, DifferenceChoice::ImplicitLU, "implicit LU = N4 with Gauss matrices");
        compare(d, DifferenceChoice::Householder, "Householder = N4 with reflections");
    }

    const DifferenceChoice choices[] = {DifferenceChoice::ImplicitLU, DifferenceChoice::Householder,
                                        DifferenceChoice::Projection};
    const char* names[] = {"implicit LU", "Householder", "projection"};

    // ---- 3. cost ---------------------------------------------------------------------------------
    for (int c = 0; c < 3; ++c)
        for (int t : {0, 2}) {
            const long long n = 20;
            Problem P = broyden_tridiagonal(n);
            P.sys.grad = nullptr;  // a call would throw
            DifferenceOptions d; d.choice = choices[c]; d.extra_steps = t;
            NonlinearOptions o; o.eps_f = 1e-10;
            const NonlinearResult r = solve_difference_abs(P.sys, P.x0, d, o);
            const long long it = r.stats.iterations;
            check(r.converged && r.stats.partial_derivatives == it * n * (n + 1) / 2 &&
                      r.stats.component_evals == n + it * (n * (n + 1) / 2 + n * (t + 2)),
                  std::string(names[c]) + ", t = " + std::to_string(t) + ": converges in " + std::to_string(it) +
                      " iterations with m(m+1)/2 differences each");
        }

    // ---- 4. order ----------------------------------------------------------------------------------
    {
        const std::size_t n = 10;
        Problem P = broyden_tridiagonal(n);
        NonlinearOptions acc; acc.eps_f = 1e-15;
        const Vector xs = solve_nonlinear(P.sys, P.x0, NonlinearMethod::Newton, acc).x;
        const Vector dir = random_vector(n, 5);
        // slope of log(error after one iteration) against log(error before)
        auto order = [&](DifferenceOptions d, double e0, double e1) {
            double e[2]; int k = 0;
            for (double s : {e0, e1}) {
                Vector x0 = xs;
                for (std::size_t i = 0; i < n; ++i) x0[i] += s * dir[i];
                NonlinearOptions o; o.eps_f = 0; o.max_iter = 1;
                e[k++] = max_abs_diff(solve_difference_abs(P.sys, x0, d, o, true).iterates.back(), xs);
            }
            return std::log(e[0] / e[1]) / std::log(e0 / e1);
        };
        for (int c = 0; c < 3; ++c) {
            DifferenceOptions d; d.choice = choices[c]; d.step = DifferenceStep::Residual; d.step_cap = 1.0;
            const double q = order(d, 1e-2, 1e-3);
            check(std::fabs(q - 2) < 0.25, std::string(names[c]) + ": order " + num(q) + " with h = ||F||");
        }
        DifferenceOptions big; big.noise = 1e-2;  // the fixed step is then 0.1
        const double q1 = order(big, 1e-3, 1e-4);
        check(std::fabs(q1 - 1) < 0.2, "constant h = 0.1: order " + num(q1) + " only");
        for (int t = 0; t <= 2; ++t) {
            DifferenceOptions d; d.extra_steps = t;
            const double q = order(d, 0.05, 0.02);
            check(std::fabs(q - (t + 2)) < 0.4, "N6, t = " + std::to_string(t) + ": order " + num(q));
        }
        // the rule with the previous step also converges fast
        DifferenceOptions d; d.step = DifferenceStep::PreviousStep;
        const NonlinearResult r = solve_difference_abs(P.sys, P.x0, d);
        check(r.converged && r.stats.iterations <= 8, "h = ||x_i - x_{i-1}||^2: " + std::to_string(r.stats.iterations) + " iterations");
    }

    // ---- 5. affine systems -------------------------------------------------------------------------
    for (int c = 0; c < 3; ++c) {
        const std::size_t n = 12;
        const Matrix A = well_conditioned(n, 3);
        const Vector sol = random_vector(n, 4);
        Problem P = affine(A, matvec(A, sol));
        const double e = max_abs_diff(library_sweep(P, P.x0, 0.5, choices[c], true), sol);
        check(e < 1e-11, std::string(names[c]) + ": affine system in one sweep (" + num(e) + ")");
    }

    // ---- 6. a dependent equation; values with a relative error of 1e-7 --------------------------
    for (int c = 0; c < 3; ++c) {
        NonlinearSystem s;
        s.n = 3;
        s.f = [](std::size_t i, const Vector& x) {
            const double f1 = x[0] + x[1] - 2.0;
            return i == 0 ? f1 : (i == 1 ? 2.0 * f1 : x[2] - x[0] * x[0]);
        };
        DifferenceOptions d; d.choice = choices[c];
        check(solve_difference_abs(s, {0.5, 0.5, 3.0}, d).converged, std::string(names[c]) + ": dependent equation");

        Problem P = broyden_tridiagonal(10);
        NonlinearSystem rough = P.sys;  // the same system computed in single precision
        rough.f = [f = P.sys.f](std::size_t i, const Vector& x) {
            Vector xf(x.size());
            for (std::size_t j = 0; j < x.size(); ++j) xf[j] = static_cast<float>(x[j]);
            return double(static_cast<float>(f(i, xf)));
        };
        NonlinearOptions o; o.eps_f = 2e-6;
        d.noise = 6e-8;
        const NonlinearResult good = solve_difference_abs(rough, P.x0, d, o);
        check(good.converged, std::string(names[c]) + ": single precision values, noise declared, " +
                                  std::to_string(good.stats.iterations) + " iterations");
    }
    return finish();
}

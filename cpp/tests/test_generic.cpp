// Tests for the fully parametric scaled ABS class (absla::solve_generic).
#include "absla/absla.hpp"
#include <cstdio>
#include <random>
#include <string>

static int failures = 0;
static void check(bool c, const std::string& msg) {
    if (!c) ++failures;
    std::printf("%s %s\n", c ? "ok:  " : "FAIL:", msg.c_str());
}
static absla::Matrix rnd(std::size_t m, std::size_t n, unsigned seed) {
    std::mt19937 g(seed);
    std::uniform_real_distribution<double> d(-1, 1);
    absla::Matrix A(m, n);
    for (auto& v : A.data) v = d(g);
    return A;
}
static absla::Vector mul(const absla::Matrix& A, const absla::Vector& x) {
    absla::Vector y(A.rows, 0.0);
    for (std::size_t i = 0; i < A.rows; ++i)
        for (std::size_t j = 0; j < A.cols; ++j) y[i] += A(i, j) * x[j];
    return y;
}
static double maxdiff(const absla::Vector& a, const absla::Vector& b) {
    double e = 0;
    for (std::size_t i = 0; i < a.size(); ++i) e = std::max(e, std::fabs(a[i] - b[i]));
    return e;
}

int main() {
    const std::size_t n = 60;
    absla::Matrix A = rnd(n, n, 1);
    absla::Vector xs(n);
    for (std::size_t i = 0; i < n; ++i) xs[i] = std::sin(double(i));
    absla::Vector b = mul(A, xs);

    // 1. named subclasses through the generic driver
    for (auto P : {absla::params::implicit_lu(), absla::params::implicit_lu_pivot(), absla::params::huang(),
                   absla::params::implicit_qr()}) {
        auto r = absla::solve_generic(A, b, P);
        double e = maxdiff(r.x, xs);
        check(r.compatible && !r.breakdown && r.rank == n && e < 1e-9, P.name + ", err=" + std::to_string(e));
    }
    // 2. same results as the fast fixed-method solver
    {
        auto g = absla::solve_generic(A, b, absla::params::huang());
        auto f = absla::solve(A, b, absla::Method::Huang);
        check(maxdiff(g.x, f.x) < 1e-11, "generic Huang == fast Huang");
    }
    // 3. ANY admissible z_i, w_i, H_1 solves the system (defining property of the class)
    {
        std::mt19937 g(5);
        std::normal_distribution<double> d;
        // Small system: with arbitrary (unpivoted, non-orthogonal) parameters the method is
        // exact in exact arithmetic but rounding errors grow quickly with n (~1e-5 at n=40).
        const std::size_t k = 15;
        absla::Matrix A = rnd(k, k, 21);
        absla::Vector b(k, 1.0);
        absla::Parameters P;
        P.name = "random z_i, w_i, random H_1 (15x15)";
        P.H1 = rnd(k, k, 99);
        for (std::size_t i = 0; i < k; ++i) P.H1(i, i) += 3.0;  // keep it well conditioned
        P.z = [&](const absla::State& st) { absla::Vector z(st.A.cols); for (auto& t : z) t = d(g); return z; };
        P.w = [&](const absla::State& st) { absla::Vector w(st.A.cols); for (auto& t : w) t = d(g); return w; };
        auto r = absla::solve_generic(A, b, P);
        check(r.rank == k && absla::residual_norm(A, r.x, b) < 1e-9,
              P.name + ", residual=" + std::to_string(absla::residual_norm(A, r.x, b)));
    }
    // 4. random scaling vectors v_i (scaled class) also solve it
    {
        std::mt19937 g(6);
        std::normal_distribution<double> d;
        absla::Parameters P = absla::params::huang();
        P.name = "Huang z,w with random scaling v_i";
        P.z = [](const absla::State& st) { return st.s; };  // z = H A^T v: Huang-like in the scaled class
        P.v = [&](const absla::State& st) { absla::Vector v(st.A.rows); for (auto& t : v) t = d(g); return v; };
        auto r = absla::solve_generic(A, b, P);
        check(r.rank == n && absla::residual_norm(A, r.x, b) < 1e-8, P.name);
    }
    // 5. conjugate direction subclass on an SPD matrix
    {
        absla::Matrix M = rnd(n, n, 3), S(n, n);
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = 0; j < n; ++j) {
                for (std::size_t k = 0; k < n; ++k) S(i, j) += M(k, i) * M(k, j);
                if (i == j) S(i, j) += 1.0;
            }
        auto r = absla::solve_generic(S, mul(S, xs), absla::params::abs_cholesky());
        double e = maxdiff(r.x, xs);
        check(r.rank == n && e < 1e-8, "ABS Cholesky (v_i = p_i) on SPD, err=" + std::to_string(e));
        // search directions are A-conjugate
        double c = 0;
        for (std::size_t i = 0; i < 5; ++i)
            for (std::size_t j = i + 1; j < 6; ++j) {
                auto Sp = mul(S, r.P[j]);
                double t = 0;
                for (std::size_t k = 0; k < n; ++k) t += r.P[i][k] * Sp[k];
                c = std::max(c, std::fabs(t));
            }
        check(c < 1e-8, "ABS Cholesky directions are A-conjugate");
    }
    // 6. implicit QR on an overdetermined system -> least-squares solution
    {
        absla::Matrix B = rnd(90, 40, 8);
        absla::Vector y(90);
        for (std::size_t i = 0; i < 90; ++i) y[i] = std::cos(double(i));
        auto r = absla::solve_generic(B, y, absla::params::implicit_qr());
        absla::Vector res = mul(B, r.x);
        for (std::size_t i = 0; i < 90; ++i) res[i] -= y[i];
        double g = 0;  // ||B^T (Bx - y)||_inf must vanish
        for (std::size_t j = 0; j < 40; ++j) {
            double t = 0;
            for (std::size_t i = 0; i < 90; ++i) t += B(i, j) * res[i];
            g = std::max(g, std::fabs(t));
        }
        check(r.rank == 40 && g < 1e-10, "implicit QR, 90x40 least squares, |B^T r|=" + std::to_string(g));
    }
    // 7. a bad parameter choice is reported, not silently wrong
    {
        absla::Parameters P;
        P.z = [](const absla::State& st) { return absla::Vector(st.A.cols, 0.0); };
        auto r = absla::solve_generic(A, b, P);
        check(r.breakdown, "zero z_i reported as breakdown: " + r.message);
    }
    // 8. optimally stable subclass (v_i = A^{-T} p_i, no inverse computed)
    for (auto P : {absla::params::os_huang(), absla::params::craig()}) {
        auto r = absla::solve_optimally_stable(A, b, P);
        double e = maxdiff(r.x, xs);
        double c = 0;  // search vectors must be orthogonal
        for (std::size_t i = 0; i < r.P.size(); ++i)
            for (std::size_t j = i + 1; j < r.P.size(); ++j) {
                double t = 0;
                for (std::size_t k = 0; k < n; ++k) t += r.P[i][k] * r.P[j][k];
                c = std::max(c, std::fabs(t) / (absla::detail::norm(r.P[i].data(), n) *
                                                absla::detail::norm(r.P[j].data(), n)));
            }
        bool mono = true;  // ||x_i - x*|| decreases monotonically
        double prev = 1e300;
        for (std::size_t k = 1; k <= n; k += 5) {
            auto rk = absla::solve_optimally_stable(A, b, P, {}, k);
            double d = 0;
            for (std::size_t i = 0; i < n; ++i) d += (rk.x[i] - xs[i]) * (rk.x[i] - xs[i]);
            if (d > prev * (1 + 1e-9)) mono = false;
            prev = d;
        }
        check(r.rank == n && e < 1e-9 && c < 1e-10 && mono,
              P.name + ": solves, orthogonal p_i, monotone error, err=" + std::to_string(e));
    }
    {
        auto h = absla::solve(A, b, absla::Method::Huang);
        auto o = absla::solve_optimally_stable(A, b, absla::params::os_huang());
        check(maxdiff(h.x, o.x) < 1e-11, "optimally stable Huang == basic-class Huang");
    }
    std::printf(failures ? "\n%d FAILURE(S)\n" : "\nall tests passed\n", failures);
    return failures ? 1 : 0;
}

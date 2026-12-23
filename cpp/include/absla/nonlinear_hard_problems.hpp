// nonlinear_hard_problems.hpp - the 14 standard test problems for F(x) = 0 distributed with MINPACK,
// used to test the ROBUSTNESS of the nonlinear solvers (nonlinear_robust.hpp).
//
// Source of the definitions and of the starting points:
//   J.J. More, B.S. Garbow, K.E. Hillstrom, "Testing unconstrained optimization software",
//   ACM Trans. Math. Software 7 (1981) 17-41, and the MINPACK driver for hybrd / hybrj.
// The usual experiment starts each problem from x0, 10 x0 and 100 x0 (scaled_start() in
// nonlinear_problems.hpp): the last two are far from any solution, and some have no known success.
//
// Every problem is written ONCE, as a function  fun(i, x)  returning the component f_i for a generic
// number type; the gradient row comes from forward_ad.hpp (n passes with dual numbers), so there is
// no hand-written derivative that could be wrong.  The formulas were typed for this file.
// examples/compare_minpack.py contains a second, independent transcription in Python, and the test
// program compares some values computed with it.
#pragma once
#include <cmath>
#include <string>
#include <vector>

#include "forward_ad.hpp"
#include "nonlinear_problems.hpp"

namespace absla {
namespace nlproblems {

// Builds a Problem from a generic component function  T fun(std::size_t i, const T* x).
template <class Fun>
Problem make_problem(std::string name, Vector x0, Fun fun, Vector solution = {}) {
    Problem P;
    P.name = std::move(name);
    const std::size_t n = x0.size();
    P.sys.n = n;
    P.x0 = std::move(x0);
    P.solution = std::move(solution);
    P.sys.f = [fun](std::size_t i, const Vector& x) -> double { return fun(i, x.data()); };
    P.sys.grad = [fun, n](std::size_t i, const Vector& x, double* g) {
        std::vector<Dual> xd(x.begin(), x.end());
        for (std::size_t j = 0; j < n; ++j) {  // one pass per coordinate direction
            xd[j].d = 1.0;
            g[j] = Dual(fun(i, static_cast<const Dual*>(xd.data()))).d;
            xd[j].d = 0.0;
        }
    };
    return P;
}

// 3. Two unknowns whose sizes differ by 10^6 at the solution (1.098e-5, 9.106).
inline Problem powell_badly_scaled() {
    return make_problem("Powell badly scaled", {0.0, 1.0}, [](std::size_t i, const auto* x) {
        using T = std::decay_t<decltype(x[0])>;
        if (i == 0) return T(1e4 * x[0] * x[1] - 1.0);
        return T(exp(-x[0]) + exp(-x[1]) - 1.0001);
    });
}

// 4. Wood: the gradient of Wood's function (times a constant), so the system also has solutions that
// are not minima; the Jacobian is singular on a surface between x0 and the solution.
inline Problem wood_gradient() {
    return make_problem("Wood", {-3.0, -1.0, -3.0, -1.0}, [](std::size_t i, const auto* x) {
        using T = std::decay_t<decltype(x[0])>;
        const T a = x[1] - x[0] * x[0], b = x[3] - x[2] * x[2];
        switch (i) {
            case 0: return T(-200.0 * x[0] * a - (1.0 - x[0]));
            case 1: return T(200.0 * a + 20.2 * (x[1] - 1.0) + 19.8 * (x[3] - 1.0));
            case 2: return T(-180.0 * x[2] * b - (1.0 - x[2]));
            default: return T(180.0 * b + 20.2 * (x[3] - 1.0) + 19.8 * (x[1] - 1.0));
        }
    });
}

// 5. Helical valley: the angle of (x1, x2) jumps by one turn on a half-line, a real discontinuity.
inline Problem helical_valley() {
    return make_problem("Helical valley", {-1.0, 0.0, 0.0}, [](std::size_t i, const auto* x) {
        using T = std::decay_t<decltype(x[0])>;
        const double two_pi = 6.283185307179586;
        if (i == 0) {
            T turn(value_of(x[1]) < 0.0 ? -0.25 : 0.25);  // the value for x1 = 0
            if (value_of(x[0]) != 0.0) turn = atan(x[1] / x[0]) / two_pi;
            if (value_of(x[0]) < 0.0) turn = turn + 0.5;
            return T(10.0 * (x[2] - 10.0 * turn));
        }
        if (i == 1) return T(10.0 * (sqrt(x[0] * x[0] + x[1] * x[1]) - 1.0));
        return T(x[2] * 1.0);
    }, {1.0, 0.0, 0.0});
}

// 6. Watson: the gradient of a polynomial fit; the Jacobian is very ill conditioned (n = 6, 9).
inline Problem watson_gradient(std::size_t n) {
    return make_problem("Watson n=" + std::to_string(n), Vector(n, 0.0), [n](std::size_t k, const auto* x) {
        using T = std::decay_t<decltype(x[0])>;
        T sum(0.0);
        for (int i = 1; i <= 29; ++i) {
            const double t = i / 29.0;
            T s1(0.0), s2(0.0);  // derivative and value of the polynomial at t
            double pw = 1.0;
            for (std::size_t j = 1; j < n; ++j) { s1 += double(j) * pw * x[j]; pw *= t; }
            pw = 1.0;
            for (std::size_t j = 0; j < n; ++j) { s2 += pw * x[j]; pw *= t; }
            const T r = s1 - s2 * s2 - 1.0;
            // d r / d x_k = k t^(k-1) - 2 s2 t^k, written without t^(-1)
            const double tk = std::pow(t, double(k));
            sum += r * (double(k) * (k == 0 ? 0.0 : std::pow(t, double(k) - 1.0)) - 2.0 * s2 * tk);
        }
        const T last = x[1] - x[0] * x[0] - 1.0;
        if (k == 0) sum += x[0] * (1.0 - 2.0 * last);
        if (k == 1) sum += last;
        return sum;
    });
}

// 7. Chebyquad: nodes of the equal-weight quadrature rule.  Solvable for n = 1..7 and 9.
inline Problem chebyquad_system(std::size_t n) {
    Vector x0(n);
    for (std::size_t j = 0; j < n; ++j) x0[j] = double(j + 1) / double(n + 1);
    return make_problem("Chebyquad n=" + std::to_string(n), x0, [n](std::size_t i, const auto* x) {
        using T = std::decay_t<decltype(x[0])>;
        T s(0.0);
        for (std::size_t j = 0; j < n; ++j) {  // shifted Chebyshev polynomial of degree i+1
            const T z = 2.0 * x[j] - 1.0;
            T t0(1.0), t1 = z;
            for (std::size_t d = 1; d <= i; ++d) { const T t2 = 2.0 * z * t1 - t0; t0 = t1; t1 = t2; }
            s += t1 / double(n);
        }
        if (i % 2 == 1) s += 1.0 / (double(i + 1) * double(i + 1) - 1.0);
        return s;
    });
}

// 9. Finite differences for u'' = (u + t + 1)^3 / 2, u(0) = u(1) = 0.
inline Problem discrete_boundary_value(std::size_t n) {
    const double h = 1.0 / double(n + 1);
    Vector x0(n);
    for (std::size_t j = 0; j < n; ++j) { const double t = h * double(j + 1); x0[j] = t * (t - 1.0); }
    return make_problem("Discrete BVP n=" + std::to_string(n), x0, [n, h](std::size_t i, const auto* x) {
        using T = std::decay_t<decltype(x[0])>;
        const T c = x[i] + h * double(i + 1) + 1.0;
        T s = 2.0 * x[i] + 0.5 * h * h * c * c * c;
        if (i > 0) s -= x[i - 1];
        if (i + 1 < n) s -= x[i + 1];
        return s;
    });
}

// 10. The same boundary value problem as an integral equation: full Jacobian close to I.
inline Problem discrete_integral(std::size_t n) {
    Problem P = discrete_boundary_value(n);
    const double h = 1.0 / double(n + 1);
    return make_problem("Discrete integral n=" + std::to_string(n), P.x0, [n, h](std::size_t i, const auto* x) {
        using T = std::decay_t<decltype(x[0])>;
        const double ti = h * double(i + 1);
        T s1(0.0), s2(0.0);
        for (std::size_t j = 0; j < n; ++j) {
            const double tj = h * double(j + 1);
            const T c = x[j] + tj + 1.0;
            if (j <= i) s1 += tj * c * c * c; else s2 += (1.0 - tj) * c * c * c;
        }
        return T(x[i] + 0.5 * h * ((1.0 - ti) * s1 + ti * s2));
    });
}

// 11. Trigonometric: many solutions, and local minima of ||F|| that are not solutions.
inline Problem trigonometric(std::size_t n) {
    return make_problem("Trigonometric n=" + std::to_string(n), Vector(n, 1.0 / double(n)),
                        [n](std::size_t i, const auto* x) {
        using T = std::decay_t<decltype(x[0])>;
        T s(double(n) + double(i + 1));
        for (std::size_t j = 0; j < n; ++j) s -= cos(x[j]);
        return T(s - sin(x[i]) - double(i + 1) * cos(x[i]));
    });
}

// 12. Variably dimensioned: one strongly nonlinear quantity shared by all the equations.
inline Problem variably_dimensioned(std::size_t n) {
    Vector x0(n);
    for (std::size_t j = 0; j < n; ++j) x0[j] = 1.0 - double(j + 1) / double(n);
    return make_problem("Variably dimensioned n=" + std::to_string(n), x0, [n](std::size_t i, const auto* x) {
        using T = std::decay_t<decltype(x[0])>;
        T s(0.0);
        for (std::size_t j = 0; j < n; ++j) s += double(j + 1) * (x[j] - 1.0);
        return T(x[i] - 1.0 + double(i + 1) * s * (1.0 + 2.0 * s * s));
    }, Vector(n, 1.0));
}

// 13. Broyden tridiagonal (coefficient 2 of x_i^2, unlike schubert_broyden()).
inline Problem broyden_tridiagonal(std::size_t n) {
    return make_problem("Broyden tridiagonal n=" + std::to_string(n), Vector(n, -1.0),
                        [n](std::size_t i, const auto* x) {
        using T = std::decay_t<decltype(x[0])>;
        T s = (3.0 - 2.0 * x[i]) * x[i] + 1.0;
        if (i > 0) s -= x[i - 1];
        if (i + 1 < n) s -= 2.0 * x[i + 1];
        return s;
    });
}

// 14. Broyden banded: 5 diagonals below the main one and 1 above.
inline Problem broyden_banded(std::size_t n) {
    return make_problem("Broyden banded n=" + std::to_string(n), Vector(n, -1.0),
                        [n](std::size_t i, const auto* x) {
        using T = std::decay_t<decltype(x[0])>;
        T s = x[i] * (2.0 + 5.0 * x[i] * x[i]) + 1.0;
        for (std::size_t j = (i > 5 ? i - 5 : 0); j < n && j <= i + 1; ++j)
            if (j != i) s -= x[j] * (1.0 + x[j]);
        return s;
    });
}

// The whole collection, with the dimensions of the MINPACK driver.  1, 2 and 8 come from
// nonlinear_problems.hpp.
inline std::vector<Problem> minpack_collection() {
    return {extended_rosenbrock(2), powell_singular(), powell_badly_scaled(), wood_gradient(),
            helical_valley(), watson_gradient(6), watson_gradient(9), chebyquad_system(5),
            chebyquad_system(6), chebyquad_system(7), chebyquad_system(9), brown_almost_linear(10),
            brown_almost_linear(30), brown_almost_linear(40), discrete_boundary_value(10),
            discrete_integral(10), trigonometric(10), variably_dimensioned(10), broyden_tridiagonal(10),
            broyden_banded(10)};
}

}  // namespace nlproblems
}  // namespace absla

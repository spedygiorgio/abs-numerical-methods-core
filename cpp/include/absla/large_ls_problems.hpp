// large_ls_problems.hpp - 62 nonlinear least-squares problems of any size n, for tests and benchmarks.
//
// Sources of the formulas:
//   problems  1-10   J.J. More, B.S. Garbow, K.E. Hillstrom, "Testing unconstrained optimization software",
//                    ACM TOMS 7 (1981) 17-41, problems 21-30;
//   problems 11-62   the sparse problems collected by L. Luksan and J. Vlcek, in the numbering used by
//                    E. Bodon, L. Luksan, E. Spedicato, "Numerical performance of ABS codes for nonlinear least
//                    squares", report DMSIA 27/2001, Bergamo.
// Problems 11-32 are sums of squares, with m >= n and in part with a large residual; 33-62 are square systems
// (m = n), many of them discretised differential equations (54-62).
//
// Every problem is written once, for a generic number type, so that forward_ad.hpp gives the derivatives.
// Some structures exist only for particular n: the constructor lowers n to the nearest size that fits
// (for example n = 98 for problem 22), so always read the size from the result.
//
// DIFFERENCES BETWEEN THE REPORT AND THE CODE.  The report was made with the Fortran subroutines TEST15 (problems
// 11-32) and TEST18 (33-62) of L. Luksan, https://www.cs.cas.cz/~luksan/test.html.  Where the printed formulas are
// different from those subroutines, or incomplete, this file follows the subroutines, because the tables of the
// report agree with them.  The numerical values were compared with the Fortran ones at x0 and at another point.
//   8, 30, 51  the cube contains x_k + hk + 1, not x_k + hk (as in More, Garbow and Hillstrom)
//   31         another function: the printed one is not in TEST15
//   34         signs of (1 - x_1) x_{k+2} and of the last term for k = n-1
//   49         20.2 instead of 20 in the second equation
//   50         k instead of h inside the cosine
//   54-62      the scaling of the differences, and: 54 has u_{k-1} + u_{k+1} in the place of the second difference;
//              55 has no boundary values in the second difference of v; 56 has R = 6.7; 58 has 10^4 instead of
//              1000; 60 has twice the convection term; 61 and 62 are on a grid of step 1/(N+2) with two outer layers.
#pragma once
#include <cmath>
#include <cstddef>
#include <functional>
#include <string>
#include <vector>

#include "forward_ad.hpp"

namespace absla {
namespace nlsproblems {

struct LargeLsProblem {
    int number = 0;           // 1..62, as in the report
    std::string name;
    LeastSquaresProblem prob;
    Vector x0;
};

namespace detail_large {
template <class T> T sq(T a) { return a * a; }
template <class T> T cube(T a) { return a * a * a; }
template <class T> T tangent(T a) { return sin(a) / cos(a); }
template <class T> T hyperbolic_sine(T a) { return T(0.5) * (exp(a) - exp(-a)); }
// sign(a) |a|^p, for the signomial function.
template <class T> T signed_power(T a, double p) {
    if (value_of(a) == 0.0) return T(0.0);
    return value_of(a) > 0.0 ? exp(T(p) * log(a)) : -exp(T(p) * log(-a));
}
}  // namespace detail_large

// Problem `number` (1..62) with about n variables; n >= 10 is needed by the banded structures.
inline LargeLsProblem large_problem(int number, std::size_t n_wanted) {
    using namespace detail_large;
    if (number < 1 || number > 62) throw std::invalid_argument("large_problem: the number goes from 1 to 62");
    if (n_wanted < 10) throw std::invalid_argument("large_problem: n >= 10 is required");
    int n = static_cast<int>(n_wanted);
    LargeLsProblem P;
    P.number = number;

    // In the bodies below x and f are used with indices from 1, as in the printed formulas: X(k), R(k).
    // `finish` fixes the sizes, the starting point (a function of the index, from 1) and the residuals.
    auto finish = [&P](const char* name, int m, int nn, std::function<double(int)> start, auto body) {
        P.name = name;
        P.x0.resize(static_cast<std::size_t>(nn));
        for (int l = 1; l <= nn; ++l) P.x0[static_cast<std::size_t>(l - 1)] = start(l);
        P.prob = make_least_squares_problem(static_cast<std::size_t>(m), static_cast<std::size_t>(nn), body);
    };
    auto constant = [](double c) { return [c](int) { return c; }; };
    const double s5 = std::sqrt(5.0), s10 = std::sqrt(10.0), s90 = std::sqrt(90.0);

#define ABSLA_X(k) x[(k) - 1]
#define ABSLA_R(k) r[(k) - 1]
#define ABSLA_BODY [=](const auto* x, auto* r)
#define ABSLA_T using T = std::decay_t<decltype(r[0])>
    switch (number) {
    // ------------------------------------------------------------------ More, Garbow, Hillstrom 21-30
    case 1:
        n -= n % 2;
        finish("extended Rosenbrock", n, n, [](int l) { return l % 2 ? -1.2 : 1.0; }, ABSLA_BODY {
            for (int k = 1; k <= n; k += 2) {
                ABSLA_R(k) = 10.0 * (ABSLA_X(k + 1) - sq(ABSLA_X(k)));
                ABSLA_R(k + 1) = 1.0 - ABSLA_X(k);
            }
        });
        break;
    case 2: case 44:
        n -= n % 4;
        finish("extended Powell singular", n, n,
               [](int l) { return l % 4 == 1 ? 3.0 : l % 4 == 2 ? -1.0 : l % 4 == 3 ? 0.0 : 1.0; }, ABSLA_BODY {
            for (int k = 1; k <= n; k += 4) {
                ABSLA_R(k) = ABSLA_X(k) + 10.0 * ABSLA_X(k + 1);
                ABSLA_R(k + 1) = s5 * (ABSLA_X(k + 2) - ABSLA_X(k + 3));
                ABSLA_R(k + 2) = sq(ABSLA_X(k + 1) - 2.0 * ABSLA_X(k + 2));
                ABSLA_R(k + 3) = s10 * sq(ABSLA_X(k) - ABSLA_X(k + 3));
            }
        });
        break;
    case 3:
        finish("penalty I", n + 1, n, [](int l) { return double(l); }, ABSLA_BODY {
            ABSLA_T;
            T s = -0.25;
            for (int k = 1; k <= n; ++k) {
                ABSLA_R(k) = std::sqrt(1e-5) * (ABSLA_X(k) - 1.0);
                s += sq(ABSLA_X(k));
            }
            ABSLA_R(n + 1) = s;
        });
        break;
    case 4:
        finish("penalty II", 2 * n, n, constant(0.5), ABSLA_BODY {
            ABSLA_T;
            const double a = std::sqrt(1e-5);
            ABSLA_R(1) = ABSLA_X(1) - 0.2;
            for (int k = 2; k <= n; ++k) {
                const double y = std::exp(k / 10.0) + std::exp((k - 1) / 10.0);
                ABSLA_R(k) = a * (exp(ABSLA_X(k) / 10.0) + exp(ABSLA_X(k - 1) / 10.0) - y);
                ABSLA_R(n + k - 1) = a * (exp(ABSLA_X(k) / 10.0) - std::exp(-0.1));
            }
            T s = -1.0;
            for (int k = 1; k <= n; ++k) s += double(n - k + 1) * sq(ABSLA_X(k));
            ABSLA_R(2 * n) = s;
        });
        break;
    case 5:
        finish("variably dimensioned", n + 2, n, [n](int l) { return 1.0 - double(l) / n; }, ABSLA_BODY {
            ABSLA_T;
            T s = 0.0;
            for (int k = 1; k <= n; ++k) {
                ABSLA_R(k) = ABSLA_X(k) - 1.0;
                s += double(k) * (ABSLA_X(k) - 1.0);
            }
            ABSLA_R(n + 1) = s;
            ABSLA_R(n + 2) = s * s;
        });
        break;
    case 6:
        finish("trigonometric", n, n, constant(1.0 / n), ABSLA_BODY {
            ABSLA_T;
            T s = 0.0;
            for (int k = 1; k <= n; ++k) s += cos(ABSLA_X(k));
            for (int k = 1; k <= n; ++k)
                ABSLA_R(k) = double(n) - s + double(k) * (1.0 - cos(ABSLA_X(k))) - sin(ABSLA_X(k));
        });
        break;
    case 7:
        finish("Brown almost linear", n, n, constant(0.5), ABSLA_BODY {
            ABSLA_T;
            T s = 0.0, p = 1.0;
            for (int k = 1; k <= n; ++k) { s += ABSLA_X(k); p *= ABSLA_X(k); }
            for (int k = 1; k < n; ++k) ABSLA_R(k) = ABSLA_X(k) + s - double(n + 1);
            ABSLA_R(n) = p - 1.0;
        });
        break;
    case 8: case 30: case 51: {
        const double h = 1.0 / (n + 1), shift = number == 30 ? 1.0 : 0.0;
        finish(number == 30 ? "shifted boundary value" : "discrete boundary value", n, n,
               [h](int l) { return l * h * (l * h - 1.0); }, ABSLA_BODY {
            ABSLA_T;
            for (int k = 1; k <= n; ++k) {
                T s = 2.0 * ABSLA_X(k) + 0.5 * h * h * cube(ABSLA_X(k) + (h * k + 1.0)) + shift;
                if (k > 1) s -= ABSLA_X(k - 1);
                if (k < n) s -= ABSLA_X(k + 1);
                ABSLA_R(k) = s;
            }
        });
        break;
    }
    case 9: {
        const double h = 1.0 / (n + 1);
        finish("discrete integral equation", n, n, [h](int l) { return l * h * (l * h - 1.0); }, ABSLA_BODY {
            ABSLA_T;
            // Running sums: below = sum_{j<=k} t_j c_j, above = sum_{j>k} (1 - t_j) c_j, c_j = (x_j + t_j + 1)^3.
            T below = 0.0, above = 0.0;
            for (int j = 1; j <= n; ++j) above += (1.0 - j * h) * cube(ABSLA_X(j) + (j * h + 1.0));
            for (int k = 1; k <= n; ++k) {
                const double t = k * h;
                const T c = cube(ABSLA_X(k) + (t + 1.0));
                below += t * c;
                above -= (1.0 - t) * c;
                ABSLA_R(k) = ABSLA_X(k) + 0.5 * h * ((1.0 - t) * below + t * above);
            }
        });
        break;
    }
    case 10: case 15:
        finish("Broyden tridiagonal", n, n, constant(-1.0), ABSLA_BODY {
            ABSLA_T;
            const double next = number == 10 ? 2.0 : 1.0;   // the two sources differ in this coefficient
            for (int k = 1; k <= n; ++k) {
                T s = (3.0 - 2.0 * ABSLA_X(k)) * ABSLA_X(k) + 1.0;
                if (k > 1) s -= ABSLA_X(k - 1);
                if (k < n) s -= next * ABSLA_X(k + 1);
                ABSLA_R(k) = s;
            }
        });
        break;
    // ------------------------------------------------------------------ sums of squares
    case 11:
        finish("chained Rosenbrock", 2 * (n - 1), n, [](int l) { return l % 2 ? -1.2 : 1.0; }, ABSLA_BODY {
            for (int i = 1; i < n; ++i) {
                ABSLA_R(2 * i - 1) = 10.0 * (sq(ABSLA_X(i)) - ABSLA_X(i + 1));
                ABSLA_R(2 * i) = ABSLA_X(i) - 1.0;
            }
        });
        break;
    case 12:
        n -= n % 2;
        finish("chained Wood", 3 * (n - 2), n,
               [](int l) { return l % 2 ? (l <= 4 ? -3.0 : -2.0) : (l <= 4 ? -1.0 : 0.0); }, ABSLA_BODY {
            int k = 0;
            for (int i = 1; i <= n - 3; i += 2, k += 6) {
                ABSLA_R(k + 1) = 10.0 * (sq(ABSLA_X(i)) - ABSLA_X(i + 1));
                ABSLA_R(k + 2) = ABSLA_X(i) - 1.0;
                ABSLA_R(k + 3) = s90 * (sq(ABSLA_X(i + 2)) - ABSLA_X(i + 3));
                ABSLA_R(k + 4) = ABSLA_X(i + 2) - 1.0;
                ABSLA_R(k + 5) = s10 * (ABSLA_X(i + 1) + ABSLA_X(i + 3) - 2.0);
                ABSLA_R(k + 6) = (ABSLA_X(i + 1) - ABSLA_X(i + 3)) / s10;
            }
        });
        break;
    case 13:
        n -= n % 2;
        finish("chained Powell singular", 2 * (n - 2), n,
               [](int l) { return l % 4 == 1 ? 3.0 : l % 4 == 2 ? -1.0 : l % 4 == 3 ? 0.0 : 1.0; }, ABSLA_BODY {
            int k = 0;
            for (int i = 1; i <= n - 3; i += 2, k += 4) {
                ABSLA_R(k + 1) = ABSLA_X(i) + 10.0 * ABSLA_X(i + 1);
                ABSLA_R(k + 2) = s5 * (ABSLA_X(i + 2) - ABSLA_X(i + 3));
                ABSLA_R(k + 3) = sq(ABSLA_X(i + 1) - 2.0 * ABSLA_X(i + 2));
                ABSLA_R(k + 4) = s10 * sq(ABSLA_X(i) - ABSLA_X(i + 3));
            }
        });
        break;
    case 14:
        n -= n % 2;
        finish("chained Cragg-Levy", 5 * (n - 2) / 2, n, [](int l) { return l == 1 ? 1.0 : 2.0; }, ABSLA_BODY {
            int k = 0;
            for (int i = 1; i <= n - 3; i += 2, k += 5) {
                ABSLA_R(k + 1) = sq(exp(ABSLA_X(i)) - ABSLA_X(i + 1));
                ABSLA_R(k + 2) = 10.0 * cube(ABSLA_X(i + 1) - ABSLA_X(i + 2));
                ABSLA_R(k + 3) = sq(tangent(ABSLA_X(i + 2) - ABSLA_X(i + 3)));
                ABSLA_R(k + 4) = sq(sq(ABSLA_X(i)));
                ABSLA_R(k + 5) = ABSLA_X(i + 3) - 1.0;
            }
        });
        break;
    case 16: case 47:
        finish("Broyden banded", n, n, constant(-1.0), ABSLA_BODY {
            ABSLA_T;
            for (int k = 1; k <= n; ++k) {
                T s = (2.0 + 5.0 * sq(ABSLA_X(k))) * ABSLA_X(k) + 1.0;
                for (int j = std::max(1, k - 5); j <= std::min(n, k + 1); ++j) s += ABSLA_X(j) * (1.0 + ABSLA_X(j));
                ABSLA_R(k) = s;
            }
        });
        break;
    case 17:
        finish("chained Freudenstein-Roth", 2 * (n - 1), n, [n](int l) { return l < n ? 0.5 : -2.0; }, ABSLA_BODY {
            for (int i = 1; i < n; ++i) {
                const auto z = ABSLA_X(i + 1);
                ABSLA_R(2 * i - 1) = ABSLA_X(i) + z * ((5.0 - z) * z - 2.0) - 13.0;
                ABSLA_R(2 * i) = ABSLA_X(i) + z * ((1.0 + z) * z - 14.0) - 29.0;
            }
        });
        break;
    case 18: {
        n -= n % 4;      // m = 5n must be divisible by 4 and n by 2
        const int m = 5 * n;
        finish("Wright-Holt zero residual", m, n, [](int l) { return sq(std::sin(double(l))); }, ABSLA_BODY {
            ABSLA_T;
            for (int k = 1; k <= m; ++k) {
                const int a = k <= m / 2 ? 1 : 2, b = 5 - k / (m / 4), c = k % 5 + 1, i = k % (n / 2) + 1;
                T u = 1.0, v = 1.0, p = 1.0;
                for (int t = 0; t < a; ++t) u *= ABSLA_X(i);
                for (int t = 0; t < b; ++t) v *= ABSLA_X(i + n / 2);
                for (int t = 0; t < c; ++t) p *= u - v;
                ABSLA_R(k) = p;
            }
        });
        break;
    }
    case 19:
        n -= n % 2;
        finish("Toint quadratic merging", 3 * (n - 2), n, constant(5.0), ABSLA_BODY {
            int k = 0;
            for (int i = 1; i <= n - 3; i += 2, k += 6) {
                const auto a = ABSLA_X(i), b = ABSLA_X(i + 1), c = ABSLA_X(i + 2), d = ABSLA_X(i + 3);
                ABSLA_R(k + 1) = a + 3.0 * b * (c - 1.0) + sq(d) - 1.0;
                ABSLA_R(k + 2) = sq(a + b) + sq(c - 1.0) - d - 3.0;
                ABSLA_R(k + 3) = a * b - c * d;
                ABSLA_R(k + 4) = 2.0 * a * c + b * d - 3.0;
                ABSLA_R(k + 5) = sq(a + b + c + d) + sq(a - 1.0);
                ABSLA_R(k + 6) = a * b * c * d + sq(d - 1.0) - 1.0;
            }
        });
        break;
    case 20:
        finish("chained exponential", 2 * n - 1, n, constant(0.2), ABSLA_BODY {
            ABSLA_T;
            for (int i = 1; i <= n; ++i) {
                T s = 0.0;
                if (i > 1) s += 8.0 - exp(3.0 * ABSLA_X(i - 1)) - exp(3.0 * ABSLA_X(i));
                if (i < n) s += 4.0 - exp(ABSLA_X(i)) - exp(ABSLA_X(i + 1));
                ABSLA_R(2 * i - 1) = s;
                if (i < n) ABSLA_R(2 * i) = 6.0 - exp(2.0 * ABSLA_X(i)) - exp(2.0 * ABSLA_X(i + 1));
            }
        });
        break;
    case 21:
        finish("chained serpentine", 2 * (n - 1), n, constant(-0.8), ABSLA_BODY {
            for (int i = 1; i < n; ++i) {
                ABSLA_R(2 * i - 1) = 10.0 * (2.0 * ABSLA_X(i) / (1.0 + sq(ABSLA_X(i))) - ABSLA_X(i + 1));
                ABSLA_R(2 * i) = ABSLA_X(i) - 1.0;
            }
        });
        break;
    case 22:
        n -= (n - 2) % 3;
        finish("chained HS47", 6 * ((n - 2) / 3), n, constant(-1.0), ABSLA_BODY {
            int k = 0;
            for (int i = 1; i <= n - 4; i += 3, k += 6) {
                const auto a = ABSLA_X(i), b = ABSLA_X(i + 1), c = ABSLA_X(i + 2), d = ABSLA_X(i + 3), e = ABSLA_X(i + 4);
                ABSLA_R(k + 1) = 10.0 * (sq(a) - b);
                ABSLA_R(k + 2) = c - 1.0;
                ABSLA_R(k + 3) = sq(d - 1.0);
                ABSLA_R(k + 4) = cube(e - 1.0);
                ABSLA_R(k + 5) = sq(a) * d + sin(d - e) - 10.0;
                ABSLA_R(k + 6) = b + sq(sq(c)) * sq(d) - 20.0;
            }
        });
        break;
    case 23:
        n -= (n - 2) % 3;
        finish("chained HS48", 7 * ((n - 2) / 3), n, constant(-1.0), ABSLA_BODY {
            int k = 0;
            for (int i = 1; i <= n - 4; i += 3, k += 7) {
                const auto a = ABSLA_X(i), b = ABSLA_X(i + 1), c = ABSLA_X(i + 2), d = ABSLA_X(i + 3), e = ABSLA_X(i + 4);
                ABSLA_R(k + 1) = 10.0 * (sq(a) - b);
                ABSLA_R(k + 2) = 10.0 * (sq(b) - c);
                ABSLA_R(k + 3) = sq(c - d);
                ABSLA_R(k + 4) = sq(d - e);
                ABSLA_R(k + 5) = a + sq(b) + c - 30.0;
                ABSLA_R(k + 6) = b - sq(c) + d - 10.0;
                ABSLA_R(k + 7) = a * e - 10.0;
            }
        });
        break;
    case 31:
        n -= (n - 2) % 3;
        finish("chained HS53", 7 * ((n - 2) / 3), n, constant(-1.0), ABSLA_BODY {
            int k = 0;
            for (int i = 1; i <= n - 4; i += 3, k += 7) {
                const auto a = ABSLA_X(i), b = ABSLA_X(i + 1), c = ABSLA_X(i + 2), d = ABSLA_X(i + 3), e = ABSLA_X(i + 4);
                ABSLA_R(k + 1) = 10.0 * (sq(a) - b);
                ABSLA_R(k + 2) = b + c - 2.0;
                ABSLA_R(k + 3) = d - 1.0;
                ABSLA_R(k + 4) = e - 1.0;
                ABSLA_R(k + 5) = a + 3.0 * b;
                ABSLA_R(k + 6) = c + d - 2.0 * e;
                ABSLA_R(k + 7) = 10.0 * (sq(b) - e);
            }
        });
        break;
    case 24: case 25: case 26: {
        n -= n % 2;
        // Data y_j, j = 1..4, of the three functions.
        const std::vector<double> y = number == 24 ? std::vector<double>{14.4, 6.8, 4.2, 3.2}
                                    : number == 25 ? std::vector<double>{35.8, 11.2, 6.2, 4.4}
                                                   : std::vector<double>{30.6, 72.2, 124.4, 187.4};
        finish(number == 24 ? "sparse signomial" : number == 25 ? "sparse exponential" : "sparse trigonometric",
               2 * (n - 2), n,
               [](int l) { return l % 4 == 1 ? -0.8 : l % 4 == 2 ? 1.2 : l % 4 == 3 ? -1.2 : 0.8; }, ABSLA_BODY {
            ABSLA_T;
            for (int k = 1; k <= 2 * (n - 2); ++k) {
                const int i = 2 * ((k + 3) / 4) - 2, j = (k - 1) % 4 + 1;
                T s = y[static_cast<std::size_t>(j - 1)];
                if (number == 26) {
                    for (int q = 1; q <= 4; ++q)
                        s -= double((q % 2 ? -1 : 1) * j * q * q) * sin(ABSLA_X(i + q)) + double(j * j * q) * cos(ABSLA_X(i + q));
                } else {
                    for (int p = 1; p <= 3; ++p) {
                        T prod = 1.0, sum = 0.0;
                        for (int q = 1; q <= 4; ++q) {
                            if (number == 24) prod *= signed_power(ABSLA_X(i + q), double(q) / (p * j));
                            else sum += ABSLA_X(i + q) * (double(q) / (p * j));
                        }
                        s -= double(p * p) / j * (number == 24 ? prod : exp(sum));
                    }
                }
                ABSLA_R(k) = s;
            }
        });
        break;
    }
    case 27: case 33: case 34: {
        n -= n % 2;
        auto start = [](int l) { const int d = std::abs((l + 7) % 8 - 4); return 0.5 - 0.1 * d; };  // .1 .2 .3 .4 .5 .4 .3 .2
        if (number != 34) {
            finish("countercurrent reactors 1", n, n, start, ABSLA_BODY {
                ABSLA_T;
                const double a = 0.5;
                for (int k = 1; k <= n; ++k) {
                    const bool odd = k % 2 == 1;
                    T s = -ABSLA_X(k) * (1.0 + 4.0 * ABSLA_X(odd ? k + 1 : k - 1));
                    if (k > 2) s += a * ABSLA_X(k - 2);
                    else if (k == 1) s += a;
                    if (k < n - 1) s -= (odd ? 1.0 - a : 2.0 - a) * ABSLA_X(k + 2);
                    else if (k == n) s -= 2.0 - a;
                    ABSLA_R(k) = s;
                }
            });
        } else {
            finish("countercurrent reactors 2", n, n, start, ABSLA_BODY {
                const double a = 0.414214;
                const auto u = ABSLA_X(1);
                ABSLA_R(1) = u - (1.0 - u) * ABSLA_X(3) - a * (1.0 + 4.0 * ABSLA_X(2));
                ABSLA_R(2) = -(1.0 - u) * ABSLA_X(4) - a * (1.0 + 4.0 * ABSLA_X(2));
                ABSLA_R(3) = a * u - (1.0 - u) * ABSLA_X(5) - ABSLA_X(3) * (1.0 + 4.0 * ABSLA_X(2));
                for (int k = 4; k < n - 1; ++k)
                    ABSLA_R(k) = u * ABSLA_X(k - 2) - (1.0 - u) * ABSLA_X(k + 2) - ABSLA_X(k) * (1.0 + 4.0 * ABSLA_X(k - 1));
                ABSLA_R(n - 1) = u * ABSLA_X(n - 3) - ABSLA_X(n - 1) * (1.0 + 4.0 * ABSLA_X(n - 2));
                ABSLA_R(n) = u * ABSLA_X(n - 2) - (1.0 - u) - ABSLA_X(n) * (1.0 + 4.0 * ABSLA_X(n - 1));
            });
        }
        break;
    }
    case 28: case 39: case 40: case 41: {
        // Tridiagonal, five-diagonal, seven-diagonal: each adds one more pair of terms to the previous one.
        const int extra = number == 41 ? 2 : number == 40 ? 1 : 0;
        finish(extra == 0 ? "tridiagonal" : extra == 1 ? "five-diagonal" : "seven-diagonal", n, n,
               constant(extra == 0 ? 12.0 : extra == 1 ? -2.0 : -3.0), ABSLA_BODY {
            ABSLA_T;
            for (int k = 1; k <= n; ++k) {
                T s = 0.0;
                if (k > 1) s += 8.0 * ABSLA_X(k) * (sq(ABSLA_X(k)) - ABSLA_X(k - 1)) - 2.0 * (1.0 - ABSLA_X(k));
                if (k < n) s += 4.0 * (ABSLA_X(k) - sq(ABSLA_X(k + 1)));
                for (int e = 1; e <= extra; ++e) {
                    if (k - e >= 1 && k > 2) s += sq(ABSLA_X(k - e));
                    else if (extra == 2 && k == 2 && e == 1) s += sq(ABSLA_X(1));   // present only in 41
                    if (k - e - 1 >= 1) s -= ABSLA_X(k - e - 1);
                    if (k + e <= n && (extra == 2 || k + e < n)) s += ABSLA_X(k + e);
                    if (k + e + 1 <= n) s -= sq(ABSLA_X(k + e + 1));
                }
                ABSLA_R(k) = s;
            }
        });
        break;
    }
    case 29: case 42:
        finish("structured Jacobian", n, n, constant(-1.0), ABSLA_BODY {
            ABSLA_T;
            const T tail = 3.0 * ABSLA_X(n - 4) - ABSLA_X(n - 3) - ABSLA_X(n - 2) + 0.5 * ABSLA_X(n - 1) - ABSLA_X(n) + 1.0;
            for (int k = 1; k <= n; ++k) {
                T s = (3.0 - 2.0 * ABSLA_X(k)) * ABSLA_X(k) + tail;
                if (k > 1) s -= ABSLA_X(k - 1);
                if (k < n) s -= 2.0 * ABSLA_X(k + 1);
                ABSLA_R(k) = s;
            }
        });
        break;
    case 32:
        finish("attracting-repelling", 2 * (n - 1), n, [](int l) { return l % 2 ? -1.2 : 1.0; }, ABSLA_BODY {
            ABSLA_R(1) = ABSLA_X(1) - 1.0;
            for (int k = 2; k <= 2 * (n - 1); ++k) {
                const int i = k / 2;
                if (k % 2 == 0) ABSLA_R(k) = 10.0 * (sq(ABSLA_X(i)) - ABSLA_X(i + 1));
                else ABSLA_R(k) = 2.0 * exp(-sq(ABSLA_X(i) - ABSLA_X(i + 1))) + exp(-2.0 * sq(ABSLA_X(i + 1) - ABSLA_X(i + 2)));
            }
        });
        break;
    // ------------------------------------------------------------------ square systems
    case 35:
        n -= n % 5;
        finish("trigonometric system", n, n, constant(1.0 / n), ABSLA_BODY {
            ABSLA_T;
            for (int l = 0; 5 * l < n; ++l) {
                T s = 0.0;
                for (int j = 5 * l + 1; j <= 5 * l + 5; ++j) s += cos(ABSLA_X(j));
                for (int k = 5 * l + 1; k <= 5 * l + 5; ++k)
                    ABSLA_R(k) = 5.0 - double(l + 1) * (1.0 - cos(ABSLA_X(k))) - sin(ABSLA_X(k)) - s;
            }
        });
        break;
    case 36:
        finish("trigexp 1", n, n, constant(0.0), ABSLA_BODY {
            ABSLA_T;
            for (int k = 1; k <= n; ++k) {
                T s = 0.0;
                if (k < n) s += 3.0 * cube(ABSLA_X(k)) + 2.0 * ABSLA_X(k + 1) - 5.0 +
                                sin(ABSLA_X(k) - ABSLA_X(k + 1)) * sin(ABSLA_X(k) + ABSLA_X(k + 1));
                if (k > 1) s += 4.0 * ABSLA_X(k) - ABSLA_X(k - 1) * exp(ABSLA_X(k - 1) - ABSLA_X(k)) - 3.0;
                ABSLA_R(k) = s;
            }
        });
        break;
    case 37:
        n -= 1 - n % 2;
        finish("trigexp 2", n, n, constant(1.0), ABSLA_BODY {
            ABSLA_T;
            for (int k = 1; k <= n; ++k) {
                T s = 0.0;
                if (k % 2 == 0) {
                    s = 4.0 * ABSLA_X(k) - (ABSLA_X(k - 1) - ABSLA_X(k + 1)) * exp(ABSLA_X(k - 1) - ABSLA_X(k) - ABSLA_X(k + 1)) - 3.0;
                } else {
                    if (k > 1) s += -6.0 * cube(ABSLA_X(k - 2) - ABSLA_X(k)) + 10.0 - 4.0 * ABSLA_X(k - 1) -
                                    2.0 * sin(ABSLA_X(k - 2) - ABSLA_X(k - 1) - ABSLA_X(k)) * sin(ABSLA_X(k - 2) + ABSLA_X(k - 1) - ABSLA_X(k));
                    if (k < n) s += 3.0 * cube(ABSLA_X(k) - ABSLA_X(k + 2)) - 5.0 + 2.0 * ABSLA_X(k + 1) +
                                    sin(ABSLA_X(k) - ABSLA_X(k + 1) - ABSLA_X(k + 2)) * sin(ABSLA_X(k) + ABSLA_X(k + 1) - ABSLA_X(k + 2));
                }
                ABSLA_R(k) = s;
            }
        });
        break;
    case 38:
        finish("singular Broyden", n, n, constant(-1.0), ABSLA_BODY {
            ABSLA_T;
            for (int k = 1; k <= n; ++k) {
                T s = (3.0 - 2.0 * ABSLA_X(k)) * ABSLA_X(k) + 1.0;
                if (k > 1) s -= ABSLA_X(k - 1);
                if (k < n) s -= 2.0 * ABSLA_X(k + 1);
                ABSLA_R(k) = s * s;
            }
        });
        break;
    case 43:
        n -= n % 2;
        finish("extended Freudenstein-Roth", n, n, [](int l) { return l % 2 ? 90.0 : 60.0; }, ABSLA_BODY {
            for (int k = 1; k <= n; k += 2) {
                const auto z = ABSLA_X(k + 1);
                ABSLA_R(k) = ABSLA_X(k) + ((5.0 - z) * z - 2.0) * z - 13.0;
                ABSLA_R(k + 1) = ABSLA_X(k) + ((z + 1.0) * z - 14.0) * z - 29.0;
            }
        });
        break;
    case 45:
        n -= n % 4;
        finish("extended Cragg-Levy", n, n, [](int l) { return l % 4 == 1 ? 1.0 : 2.0; }, ABSLA_BODY {
            for (int k = 1; k <= n; k += 4) {
                ABSLA_R(k) = sq(exp(ABSLA_X(k)) - ABSLA_X(k + 1));
                ABSLA_R(k + 1) = 10.0 * cube(ABSLA_X(k + 1) - ABSLA_X(k + 2));
                ABSLA_R(k + 2) = sq(tangent(ABSLA_X(k + 2) - ABSLA_X(k + 3)));
                ABSLA_R(k + 3) = ABSLA_X(k + 3) - 1.0;
            }
        });
        break;
    case 46:
        finish("Broyden tridiagonal 2", n, n, constant(-1.0), ABSLA_BODY {
            ABSLA_T;
            for (int k = 1; k <= n; ++k) {
                T s = ABSLA_X(k) * (0.5 * ABSLA_X(k) - 3.0) - 1.0;
                if (k > 1) s += ABSLA_X(k - 1);
                if (k < n) s += 2.0 * ABSLA_X(k + 1);
                ABSLA_R(k) = s;
            }
        });
        break;
    case 48:
        n -= n % 2;
        finish("extended Powell badly scaled", n, n, [](int l) { return l % 2 ? 0.0 : 1.0; }, ABSLA_BODY {
            for (int k = 1; k <= n; k += 2) {
                ABSLA_R(k) = 10000.0 * ABSLA_X(k) * ABSLA_X(k + 1) - 1.0;
                ABSLA_R(k + 1) = exp(-ABSLA_X(k)) + exp(-ABSLA_X(k + 1)) - 1.0001;
            }
        });
        break;
    case 49:
        n -= n % 4;
        finish("extended Wood", n, n, [](int l) { return l % 2 ? -3.0 : -1.0; }, ABSLA_BODY {
            for (int k = 1; k <= n; k += 4) {
                const auto a = ABSLA_X(k), b = ABSLA_X(k + 1), c = ABSLA_X(k + 2), d = ABSLA_X(k + 3);
                ABSLA_R(k) = -200.0 * a * (b - sq(a)) - (1.0 - a);
                ABSLA_R(k + 1) = 200.0 * (b - sq(a)) + 20.2 * (b - 1.0) + 19.8 * (d - 1.0);
                ABSLA_R(k + 2) = -180.0 * c * (d - sq(c)) - (1.0 - c);
                ABSLA_R(k + 3) = 180.0 * (d - sq(c)) + 20.2 * (d - 1.0) + 19.8 * (b - 1.0);
            }
        });
        break;
    case 50:
        finish("tridiagonal exponential", n, n, constant(1.5), ABSLA_BODY {
            ABSLA_T;
            for (int k = 1; k <= n; ++k) {
                T s = ABSLA_X(k);
                if (k > 1) s += ABSLA_X(k - 1);
                if (k < n) s += ABSLA_X(k + 1);
                ABSLA_R(k) = ABSLA_X(k) - exp(cos(double(k) * s));
            }
        });
        break;
    case 52:
        finish("Brent", n, n, constant(10.0), ABSLA_BODY {
            ABSLA_T;
            for (int k = 1; k <= n; ++k) {
                const T a = k > 1 ? T(ABSLA_X(k - 1)) : T(0.0), b = k < n ? T(ABSLA_X(k + 1)) : T(20.0);
                ABSLA_R(k) = 3.0 * ABSLA_X(k) * (b - 2.0 * ABSLA_X(k) + a) + sq(b - a) / 4.0;
            }
        });
        break;
    case 53:
        finish("Troesch", n, n, constant(1.0), ABSLA_BODY {
            ABSLA_T;
            const double h = 1.0 / (n + 1), rho = 10.0;
            for (int k = 1; k <= n; ++k) {
                T s = 2.0 * ABSLA_X(k) + rho * h * h * hyperbolic_sine(rho * ABSLA_X(k));
                if (k > 1) s -= ABSLA_X(k - 1);
                s -= k < n ? T(ABSLA_X(k + 1)) : T(1.0);
                ABSLA_R(k) = s;
            }
        });
        break;
    // ------------------------------------------------------------------ discretised differential equations
    case 54: {
        const double h = 1.0 / (n + 2);
        finish("flow in a channel", n, n, [h](int l) { return sq((l + 0.5) * h - 0.5); }, ABSLA_BODY {
            ABSLA_T;
            // u'''' = R (u' u'' - u u'''), times h^4; u = 0 in the two nodes on the left, 1 in the two on the right.
            auto u = [&](int k) -> T { return k < 1 ? T(0.0) : k > n ? T(1.0) : T(ABSLA_X(k)); };
            for (int k = 1; k <= n; ++k) {
                const T a = u(k - 2), b = u(k - 1), c = u(k), d = u(k + 1), e = u(k + 2);
                ABSLA_R(k) = a - 4.0 * b + 6.0 * c - 4.0 * d + e -
                             0.5 * 500.0 * h * ((d - b) * (b + d) - c * (e - 2.0 * d + 2.0 * b - a));
            }
        });
        break;
    }
    case 55: {
        n -= n % 2;
        const int N = n / 2;
        const double h = 1.0 / (N + 1);
        // Unknowns: x_k = u_k, x_{N+k} = v_k, k = 1..N.
        finish("swirling flow", n, n, [=](int l) { return l <= N ? sq(l * h - 0.5) : (l - N) * h - 0.5; }, ABSLA_BODY {
            ABSLA_T;
            auto u = [&](int k) -> T { return k < 1 || k > N ? T(0.0) : T(ABSLA_X(k)); };
            auto v = [&](int k) -> T { return k < 1 ? T(-1.0) : k > N ? T(1.0) : T(ABSLA_X(N + k)); };
            const double R = 500.0;
            for (int k = 1; k <= N; ++k) {
                const T a = u(k - 2), b = u(k - 1), c = u(k), d = u(k + 1), e = u(k + 2);
                const T p = v(k - 1), q = v(k), s = v(k + 1);
                ABSLA_R(k) = a - 4.0 * b + 6.0 * c - 4.0 * d + e +
                             0.5 * R * h * (c * (e - 2.0 * d + 2.0 * b - a) + h * h * q * (s - p));
                T second = -2.0 * q;
                if (k > 1) second += p;
                if (k < N) second += s;
                ABSLA_R(N + k) = second + 0.5 * R * h * (c * (s - p) + (d - b) * q);
            }
        });
        break;
    }
    default: {   // 56-62: partial differential equations on the unit square, N x N internal nodes
        const int N = static_cast<int>(std::floor(std::sqrt(double(n)) + 1e-9));
        n = N * N;
        const double h = 1.0 / (number >= 61 ? N + 2 : N + 1), pi = 3.14159265358979323846;
        const char* names[] = {"Bratu", "Poisson 1", "Poisson 2", "porous medium", "convection-diffusion",
                               "nonlinear biharmonic", "driven cavity"};
        auto start = [=](int l) {
            const double px = ((l - 1) % N + 1) * h, py = ((l - 1) / N + 1) * h;
            return number == 57 ? -1.0 : number == 59 ? 1.0 - px * py : 0.0;
        };
        finish(names[number - 56], n, n, start, ABSLA_BODY {
            ABSLA_T;
            // Value at node (i, j), i, j = -1..N+2; outside 1..N the values given by the boundary conditions.
            auto u = [&](int i, int j) -> T {
                if (i >= 1 && i <= N && j >= 1 && j <= N) return ABSLA_X((j - 1) * N + i);
                if (number == 62 && i >= 1 && i <= N && j > N)       // the moving side: two layers, opposite values
                    return T(j == N + 1 ? -0.5 * h : 0.5 * h);
                if (number >= 61) return T(0.0);
                const double px = i * h, py = j * h;
                if (number == 57) return T(i == 0 || j == 0 ? 1.0 : i == N + 1 ? 2.0 - std::exp(py) : 2.0 - std::exp(px));
                if (number == 59) return T(i == N + 1 || j == N + 1 ? 0.0 : 1.0);
                return T(0.0);
            };
            for (int j = 1; j <= N; ++j)
                for (int i = 1; i <= N; ++i) {
                    const double px = i * h, py = j * h;
                    const T c = u(i, j), w = u(i - 1, j), e = u(i + 1, j), s = u(i, j - 1), t = u(i, j + 1);
                    T v = 0.0;
                    if (number <= 60 && number != 59) v = w + e + s + t - 4.0 * c;      // h^2 times the Laplacian
                    switch (number) {
                    case 56: v += 6.7 * h * h * exp(c); break;
                    case 57: v -= h * h * cube(c) / (1.0 + px * px + py * py); break;
                    case 58:
                        v += h * h * (sin(2.0 * pi * c) + sin(pi / h * (e - w)) + sin(pi / h * (t - s)) +
                                      10000.0 * (sq(px - 0.25) + sq(py - 0.75)));
                        break;
                    case 59:
                        // Laplacian of u^2 = 2 u (Laplacian of u) + 2 |grad u|^2, derivative of u^3 = 3 u^2 u_x
                        v = 2.0 * c * (w + e + s + t - 4.0 * c) + 0.5 * (sq(e - w) + sq(t - s)) + 75.0 * h * sq(c) * (e - w);
                        if (i == 1 && j == 1) v += 50.0 * h * h;
                        break;
                    case 60:
                        v += -20.0 * h * c * (e - w + t - s) + 2000.0 * h * h * px * (1.0 - px) * py * (1.0 - py);
                        break;
                    default: {
                        // 13-point formula: h^4 times the biharmonic operator.
                        const T ww = u(i - 2, j), ee = u(i + 2, j), ss = u(i, j - 2), tt = u(i, j + 2);
                        const T sw = u(i - 1, j - 1), se = u(i + 1, j - 1), nw = u(i - 1, j + 1), ne = u(i + 1, j + 1);
                        v = 20.0 * c - 8.0 * (w + e + s + t) + 2.0 * (sw + se + nw + ne) + ww + ee + ss + tt;
                        if (number == 61) {
                            const double g = px >= 0.5 ? 1.0 : -1.0;
                            v -= 500.0 * h * h * h * h * ((value_of(c) > 0.0 ? c : T(0.0)) + g);
                        } else {
                            // Laplacians (times h^2) at the four neighbours; the two central differences give 1/(4 h^2).
                            const T lw = ww + c + sw + nw - 4.0 * w, le = ee + c + se + ne - 4.0 * e;
                            const T ls = ss + c + sw + se - 4.0 * s, lt = tt + c + nw + ne - 4.0 * t;
                            v -= 500.0 / 4.0 * ((t - s) * (le - lw) - (e - w) * (lt - ls));
                        }
                    }
                    }
                    ABSLA_R((j - 1) * N + i) = v;
                }
        });
    }
    }
#undef ABSLA_X
#undef ABSLA_R
#undef ABSLA_BODY
#undef ABSLA_T
    return P;
}

}  // namespace nlsproblems
}  // namespace absla

// nonlinear_ls_problems.hpp - standard test problems for nonlinear least squares, from
//   J.J. More, B.S. Garbow, K.E. Hillstrom, "Testing unconstrained optimization software",
//   ACM Trans. Math. Software 7 (1981) 17-41,
// with their starting points and the minima listed there (F = sum of squares, no factor 1/2).
// Data and formulas were typed again for this file; the test program checks that the solvers reach
// the published minima, which is a check on the data too.  Derivatives come from forward_ad.hpp.
//
// Also: quadratic_residual_problem(), a family with a KNOWN minimiser and chosen J and curvature,
// used to verify the local convergence theory.
#pragma once
#include <string>
#include <vector>

#include "forward_ad.hpp"

namespace absla {
namespace nlsproblems {

struct LsProblem {
    std::string name;
    LeastSquaresProblem prob;
    Vector x0;
    std::vector<double> minima;  // known values of F at local minima, the global one first
};

inline LsProblem rosenbrock() {
    return {"Rosenbrock", make_least_squares_problem(2, 2, [](const auto* x, auto* r) {
                r[0] = 10.0 * (x[1] - x[0] * x[0]);
                r[1] = 1.0 - x[0];
            }), {-1.2, 1.0}, {0.0}};
}
inline LsProblem freudenstein_roth() {
    return {"Freudenstein-Roth", make_least_squares_problem(2, 2, [](const auto* x, auto* r) {
                r[0] = -13.0 + x[0] + ((5.0 - x[1]) * x[1] - 2.0) * x[1];
                r[1] = -29.0 + x[0] + ((x[1] + 1.0) * x[1] - 14.0) * x[1];
            }), {0.5, -2.0}, {0.0, 48.98425367924}};
}
inline LsProblem powell_badly_scaled() {
    return {"Powell badly scaled", make_least_squares_problem(2, 2, [](const auto* x, auto* r) {
                r[0] = 1e4 * x[0] * x[1] - 1.0;
                r[1] = exp(-x[0]) + exp(-x[1]) - 1.0001;
            }), {0.0, 1.0}, {0.0}};
}
inline LsProblem brown_badly_scaled() {
    return {"Brown badly scaled", make_least_squares_problem(3, 2, [](const auto* x, auto* r) {
                r[0] = x[0] - 1e6;
                r[1] = x[1] - 2e-6;
                r[2] = x[0] * x[1] - 2.0;
            }), {1.0, 1.0}, {0.0}};
}
inline LsProblem beale() {
    return {"Beale", make_least_squares_problem(3, 2, [](const auto* x, auto* r) {
                r[0] = 1.5 - x[0] * (1.0 - x[1]);
                r[1] = 2.25 - x[0] * (1.0 - x[1] * x[1]);
                r[2] = 2.625 - x[0] * (1.0 - x[1] * x[1] * x[1]);
            }), {1.0, 1.0}, {0.0}};
}
inline LsProblem jennrich_sampson() {
    return {"Jennrich-Sampson", make_least_squares_problem(10, 2, [](const auto* x, auto* r) {
                for (int i = 1; i <= 10; ++i)
                    r[i - 1] = 2.0 + 2.0 * i - (exp(double(i) * x[0]) + exp(double(i) * x[1]));
            }), {0.3, 0.4}, {124.362182}};
}
inline LsProblem helical_valley() {
    return {"Helical valley", make_least_squares_problem(3, 3, [](const auto* x, auto* r) {
                const double pi = 3.14159265358979323846;
                auto theta = atan(x[1] / x[0]) / (2.0 * pi);
                if (value_of(x[0]) < 0.0) theta = theta + 0.5;
                r[0] = 10.0 * (x[2] - 10.0 * theta);
                r[1] = 10.0 * (sqrt(x[0] * x[0] + x[1] * x[1]) - 1.0);
                r[2] = x[2] * 1.0;
            }), {-1.0, 0.0, 0.0}, {0.0}};
}
inline LsProblem bard() {
    return {"Bard", make_least_squares_problem(15, 3, [](const auto* x, auto* r) {
                static const double y[15] = {0.14, 0.18, 0.22, 0.25, 0.29, 0.32, 0.35, 0.39,
                                             0.37, 0.58, 0.73, 0.96, 1.34, 2.10, 4.39};
                for (int i = 1; i <= 15; ++i) {
                    const double u = i, v = 16 - i, w = u < v ? u : v;
                    r[i - 1] = y[i - 1] - (x[0] + u / (v * x[1] + w * x[2]));
                }
            }), {1.0, 1.0, 1.0}, {8.214877e-3, 17.42869}};   // the second one is at infinity
}
inline LsProblem gaussian() {
    return {"Gaussian", make_least_squares_problem(15, 3, [](const auto* x, auto* r) {
                static const double y[8] = {0.0009, 0.0044, 0.0175, 0.0540, 0.1295, 0.2420, 0.3521, 0.3989};
                for (int i = 1; i <= 15; ++i) {
                    const double t = (8.0 - i) / 2.0;
                    auto z = t - x[2];
                    r[i - 1] = x[0] * exp(-0.5 * x[1] * z * z) - y[(i <= 8 ? i : 16 - i) - 1];
                }
            }), {0.4, 1.0, 0.0}, {1.127933e-8}};
}
inline LsProblem meyer() {
    return {"Meyer", make_least_squares_problem(16, 3, [](const auto* x, auto* r) {
                static const double y[16] = {34780, 28610, 23650, 19630, 16370, 13720, 11540, 9744,
                                             8261, 7030, 6005, 5147, 4427, 3820, 3307, 2872};
                for (int i = 1; i <= 16; ++i)
                    r[i - 1] = x[0] * exp(x[1] / (45.0 + 5.0 * i + x[2])) - y[i - 1];
            }), {0.02, 4000.0, 250.0}, {87.945855}};
}
inline LsProblem box_3d() {
    return {"Box 3-D", make_least_squares_problem(10, 3, [](const auto* x, auto* r) {
                for (int i = 1; i <= 10; ++i) {
                    const double t = 0.1 * i;
                    r[i - 1] = exp(-t * x[0]) - exp(-t * x[1]) - x[2] * (std::exp(-t) - std::exp(-10.0 * t));
                }
            }), {0.0, 10.0, 20.0}, {0.0}};
}
inline LsProblem powell_singular() {
    return {"Powell singular", make_least_squares_problem(4, 4, [](const auto* x, auto* r) {
                auto a = x[1] - 2.0 * x[2];
                auto b = x[0] - x[3];
                r[0] = x[0] + 10.0 * x[1];
                r[1] = std::sqrt(5.0) * (x[2] - x[3]);
                r[2] = a * a;
                r[3] = std::sqrt(10.0) * b * b;
            }), {3.0, -1.0, 0.0, 1.0}, {0.0}};
}
inline LsProblem wood() {
    return {"Wood", make_least_squares_problem(6, 4, [](const auto* x, auto* r) {
                r[0] = 10.0 * (x[1] - x[0] * x[0]);
                r[1] = 1.0 - x[0];
                r[2] = std::sqrt(90.0) * (x[3] - x[2] * x[2]);
                r[3] = 1.0 - x[2];
                r[4] = std::sqrt(10.0) * (x[1] + x[3] - 2.0);
                r[5] = (x[1] - x[3]) / std::sqrt(10.0);
            }), {-3.0, -1.0, -3.0, -1.0}, {0.0}};
}
inline LsProblem kowalik_osborne() {
    return {"Kowalik-Osborne", make_least_squares_problem(11, 4, [](const auto* x, auto* r) {
                static const double y[11] = {0.1957, 0.1947, 0.1735, 0.1600, 0.0844, 0.0627,
                                             0.0456, 0.0342, 0.0323, 0.0235, 0.0246};
                static const double u[11] = {4.0, 2.0, 1.0, 0.5, 0.25, 0.167, 0.125, 0.1, 0.0833, 0.0714, 0.0625};
                for (int i = 0; i < 11; ++i)
                    r[i] = y[i] - x[0] * (u[i] * u[i] + u[i] * x[1]) / (u[i] * u[i] + u[i] * x[2] + x[3]);
            }), {0.25, 0.39, 0.415, 0.39}, {3.075056e-4, 1.027345e-3}};  // the second one is at infinity
}
inline LsProblem brown_dennis() {
    return {"Brown-Dennis", make_least_squares_problem(20, 4, [](const auto* x, auto* r) {
                for (int i = 1; i <= 20; ++i) {
                    const double t = i / 5.0;
                    auto a = x[0] + t * x[1] - std::exp(t);
                    auto b = x[2] + std::sin(t) * x[3] - std::cos(t);
                    r[i - 1] = a * a + b * b;
                }
            }), {25.0, 5.0, -5.0, -1.0}, {85822.2016}};
}
inline LsProblem osborne1() {
    return {"Osborne 1", make_least_squares_problem(33, 5, [](const auto* x, auto* r) {
                static const double y[33] = {0.844, 0.908, 0.932, 0.936, 0.925, 0.908, 0.881, 0.850, 0.818,
                                             0.784, 0.751, 0.718, 0.685, 0.658, 0.628, 0.603, 0.580, 0.558,
                                             0.538, 0.522, 0.506, 0.490, 0.478, 0.467, 0.457, 0.448, 0.438,
                                             0.431, 0.424, 0.420, 0.414, 0.411, 0.406};
                for (int i = 0; i < 33; ++i)
                    r[i] = y[i] - (x[0] + x[1] * exp(-10.0 * i * x[3]) + x[2] * exp(-10.0 * i * x[4]));
            }), {0.5, 1.5, -1.0, 0.01, 0.02}, {5.464895e-5}};
}
inline LsProblem biggs_exp6() {
    return {"Biggs EXP6", make_least_squares_problem(13, 6, [](const auto* x, auto* r) {
                for (int i = 1; i <= 13; ++i) {
                    const double t = 0.1 * i;
                    const double y = std::exp(-t) - 5.0 * std::exp(-10.0 * t) + 3.0 * std::exp(-4.0 * t);
                    r[i - 1] = x[2] * exp(-t * x[0]) - x[3] * exp(-t * x[1]) + x[5] * exp(-t * x[4]) - y;
                }
            }), {1.0, 2.0, 1.0, 1.0, 1.0, 1.0}, {0.0, 5.655650e-3}};
}
inline LsProblem osborne2() {
    return {"Osborne 2", make_least_squares_problem(65, 11, [](const auto* x, auto* r) {
                static const double y[65] = {
                    1.366, 1.191, 1.112, 1.013, 0.991, 0.885, 0.831, 0.847, 0.786, 0.725, 0.746, 0.679, 0.608,
                    0.655, 0.616, 0.606, 0.602, 0.626, 0.651, 0.724, 0.649, 0.649, 0.694, 0.644, 0.624, 0.661,
                    0.612, 0.558, 0.533, 0.495, 0.500, 0.423, 0.395, 0.375, 0.372, 0.391, 0.396, 0.405, 0.428,
                    0.429, 0.523, 0.562, 0.607, 0.653, 0.672, 0.708, 0.633, 0.668, 0.645, 0.632, 0.591, 0.559,
                    0.597, 0.625, 0.739, 0.710, 0.729, 0.720, 0.636, 0.581, 0.428, 0.292, 0.162, 0.098, 0.054};
                for (int i = 0; i < 65; ++i) {
                    const double t = i / 10.0;
                    auto a = t - x[8];
                    auto b = t - x[9];
                    auto c = t - x[10];
                    r[i] = y[i] - (x[0] * exp(-t * x[4]) + x[1] * exp(-a * a * x[5]) +
                                   x[2] * exp(-b * b * x[6]) + x[3] * exp(-c * c * x[7]));
                }
            }), {1.3, 0.65, 0.65, 0.7, 0.6, 3.0, 5.0, 7.0, 2.0, 4.5, 5.5}, {4.013774e-2}};
}
inline LsProblem watson(std::size_t n) {
    std::vector<double> known;
    if (n == 6) known = {2.287670e-3};
    if (n == 9) known = {1.399760e-6};
    if (n == 12) known = {4.722381e-10};
    return {"Watson n=" + std::to_string(n), make_least_squares_problem(31, n, [n](const auto* x, auto* r) {
                for (int i = 1; i <= 29; ++i) {
                    const double t = i / 29.0;
                    auto s1 = 0.0 * x[0], s2 = 0.0 * x[0];
                    double pw = 1.0;  // t^(j-2) for the derivative term, starting from j = 2
                    for (std::size_t j = 1; j < n; ++j) { s1 += double(j) * pw * x[j]; pw *= t; }
                    pw = 1.0;
                    for (std::size_t j = 0; j < n; ++j) { s2 += pw * x[j]; pw *= t; }
                    r[i - 1] = s1 - s2 * s2 - 1.0;
                }
                r[29] = x[0] * 1.0;
                r[30] = x[1] - x[0] * x[0] - 1.0;
            }), Vector(n, 0.0), known};
}
inline LsProblem chebyquad(std::size_t n) {
    std::vector<double> known = {0.0};
    if (n == 8) known = {3.516874e-3};
    if (n == 10) known = {4.772714e-3, 6.503955e-3};
    Vector x0(n);
    for (std::size_t j = 0; j < n; ++j) x0[j] = double(j + 1) / double(n + 1);
    return {"Chebyquad n=" + std::to_string(n), make_least_squares_problem(n, n, [n](const auto* x, auto* r) {
                for (std::size_t i = 0; i < n; ++i) r[i] = 0.0;
                for (std::size_t j = 0; j < n; ++j) {   // shifted Chebyshev polynomials by recurrence
                    auto z = 2.0 * x[j] - 1.0;
                    auto t0 = 0.0 * z + 1.0;
                    auto t1 = z;
                    for (std::size_t i = 0; i < n; ++i) {
                        r[i] += t1 / double(n);
                        auto t2 = 2.0 * z * t1 - t0;
                        t0 = t1;
                        t1 = t2;
                    }
                }
                for (std::size_t i = 2; i <= n; i += 2) r[i - 1] += 1.0 / (double(i) * double(i) - 1.0);
            }), x0, known};
}

inline std::vector<LsProblem> more_garbow_hillstrom() {
    return {rosenbrock(), freudenstein_roth(), powell_badly_scaled(), brown_badly_scaled(), beale(),
            jennrich_sampson(), helical_valley(), bard(), gaussian(), meyer(), box_3d(), powell_singular(),
            wood(), kowalik_osborne(), brown_dennis(), osborne1(), biggs_exp6(), osborne2(), watson(6),
            watson(9), watson(12), chebyquad(8), chebyquad(10)};
}

// f(x) = (J x ; 1 + x^T S x / 2),  J (m x n), S symmetric.  At x* = 0 the gradient vanishes, the
// residual is (0 ; 1), the Jacobian is (J ; 0) and sum f_i Hess f_i = S exactly, so any pair (J, S)
// of the local theory can be realised.
inline LeastSquaresProblem quadratic_residual_problem(const Matrix& J, const Matrix& S) {
    const std::size_t m = J.rows, n = J.cols;
    return make_least_squares_problem(m + 1, n, [J, S, m, n](const auto* x, auto* r) {
        for (std::size_t i = 0; i < m; ++i) {
            r[i] = 0.0;
            for (std::size_t j = 0; j < n; ++j) r[i] += J(i, j) * x[j];
        }
        r[m] = 1.0;
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = 0; j < n; ++j) r[m] += 0.5 * S(i, j) * x[i] * x[j];
    });
}

}  // namespace nlsproblems
}  // namespace absla

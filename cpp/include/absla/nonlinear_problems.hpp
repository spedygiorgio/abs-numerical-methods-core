// nonlinear_problems.hpp - test problems for the nonlinear ABS solvers (nonlinear.hpp).
//
// The first four are exactly the test functions of Bodon, Del Popolo, Luksan, Spedicato,
// "Numerical performance of ABS codes for nonlinear systems of equations" (arXiv math/0106029),
// with the same starting points, so that their tables can be compared with ours
// (examples/benchmark_nonlinear.cpp).  All of them come with ANALYTIC gradients, written out
// component by component (the ABS solvers ask for one Jacobian row at a time).
//
//   extended_rosenbrock(n)   f_{2i-1} = 1 - x_{2i-1},  f_{2i} = 10 (x_{2i} - x_{2i-1}^2)
//   powell_singular()        n = 4, singular Jacobian at the solution (linear convergence)
//   brown_almost_linear(n)   n-1 linear equations + one product equation (hard for Newton)
//   schubert_broyden(n)      tridiagonal: f_i = (3 - x_i) x_i + 1 - x_{i-1} - 2 x_{i+1}
//                            (the paper's "Schubert Broyden function"; note the coefficient 1
//                            of x_i^2, not 2 as in More-Garbow-Hillstrom's "Broyden tridiagonal")
//   affine(A, b)             F(x) = A x - b, to check that a sweep is an exact linear solve
#pragma once
#include <cmath>
#include <string>

#include "matrix.hpp"
#include "nonlinear.hpp"

namespace absla {
namespace nlproblems {

// A test problem: the system, its standard starting point and (if known) a solution.
struct Problem {
    std::string name;
    NonlinearSystem sys;
    Vector x0;
    Vector solution;  // empty if not known in closed form
};

inline Problem extended_rosenbrock(std::size_t n) {
    if (n % 2) throw std::invalid_argument("extended_rosenbrock: n must be even");
    Problem P;
    P.name = "extended Rosenbrock n=" + std::to_string(n);
    P.sys.n = n;
    P.sys.f = [](std::size_t i, const Vector& x) {
        return (i % 2 == 0) ? 1.0 - x[i] : 10.0 * (x[i] - x[i - 1] * x[i - 1]);
    };
    P.sys.grad = [n](std::size_t i, const Vector& x, double* g) {
        for (std::size_t k = 0; k < n; ++k) g[k] = 0.0;
        if (i % 2 == 0) {
            g[i] = -1.0;
        } else {
            g[i] = 10.0;
            g[i - 1] = -20.0 * x[i - 1];
        }
    };
    P.x0.resize(n);
    for (std::size_t i = 0; i < n; i += 2) { P.x0[i] = -1.2; P.x0[i + 1] = 1.0; }
    P.solution.assign(n, 1.0);
    return P;
}

inline Problem powell_singular() {
    Problem P;
    P.name = "Powell singular n=4";
    P.sys.n = 4;
    const double s5 = std::sqrt(5.0), s10 = std::sqrt(10.0);
    P.sys.f = [s5, s10](std::size_t i, const Vector& x) {
        switch (i) {
            case 0: return x[0] + 10.0 * x[1];
            case 1: return s5 * (x[2] - x[3]);
            case 2: return (x[1] - 2.0 * x[2]) * (x[1] - 2.0 * x[2]);
            default: return s10 * (x[0] - x[3]) * (x[0] - x[3]);
        }
    };
    P.sys.grad = [s5, s10](std::size_t i, const Vector& x, double* g) {
        for (int k = 0; k < 4; ++k) g[k] = 0.0;
        switch (i) {
            case 0: g[0] = 1.0; g[1] = 10.0; break;
            case 1: g[2] = s5; g[3] = -s5; break;
            case 2: { double u = 2.0 * (x[1] - 2.0 * x[2]); g[1] = u; g[2] = -2.0 * u; break; }
            default: { double u = 2.0 * s10 * (x[0] - x[3]); g[0] = u; g[3] = -u; break; }
        }
    };
    P.x0 = {3.0, -1.0, 0.0, 1.0};
    P.solution = {0.0, 0.0, 0.0, 0.0};
    return P;
}

inline Problem brown_almost_linear(std::size_t n) {
    Problem P;
    P.name = "Brown almost linear n=" + std::to_string(n);
    P.sys.n = n;
    P.sys.f = [n](std::size_t i, const Vector& x) {
        if (i + 1 < n) {
            double s = 0.0;
            for (double v : x) s += v;
            return x[i] + s - static_cast<double>(n + 1);
        }
        double prod = 1.0;
        for (double v : x) prod *= v;
        return prod - 1.0;
    };
    P.sys.grad = [n](std::size_t i, const Vector& x, double* g) {
        if (i + 1 < n) {
            for (std::size_t k = 0; k < n; ++k) g[k] = 1.0;
            g[i] = 2.0;
            return;
        }
        // d/dx_k prod_j x_j = prod_{j != k} x_j, computed with prefix/suffix products (no
        // division, so it is correct also when some x_j = 0).
        double left = 1.0;
        for (std::size_t k = 0; k < n; ++k) { g[k] = left; left *= x[k]; }
        double right = 1.0;
        for (std::size_t k = n; k-- > 0;) { g[k] *= right; right *= x[k]; }
    };
    P.x0.assign(n, 0.5);
    P.solution.assign(n, 1.0);
    return P;
}

inline Problem schubert_broyden(std::size_t n) {
    Problem P;
    P.name = "Schubert Broyden n=" + std::to_string(n);
    P.sys.n = n;
    P.sys.f = [n](std::size_t i, const Vector& x) {
        double v = (3.0 - x[i]) * x[i] + 1.0;
        if (i > 0) v -= x[i - 1];
        if (i + 1 < n) v -= 2.0 * x[i + 1];
        return v;
    };
    P.sys.grad = [n](std::size_t i, const Vector& x, double* g) {
        for (std::size_t k = 0; k < n; ++k) g[k] = 0.0;
        g[i] = 3.0 - 2.0 * x[i];
        if (i > 0) g[i - 1] = -1.0;
        if (i + 1 < n) g[i + 1] = -2.0;
    };
    P.x0.assign(n, -1.0);
    return P;
}

inline Problem affine(const Matrix& A, const Vector& b) {
    Problem P;
    P.name = "affine";
    const std::size_t n = A.cols;
    P.sys.n = n;
    P.sys.f = [A, b](std::size_t i, const Vector& x) { return dot(A.row(i), x.data(), A.cols) - b[i]; };
    P.sys.grad = [A](std::size_t i, const Vector&, double* g) {
        for (std::size_t k = 0; k < A.cols; ++k) g[k] = A(i, k);
    };
    P.x0.assign(n, 0.0);
    return P;
}

// The same problem with the starting point multiplied by `scale` (the paper uses 1, 1.1, 10, 100).
inline Problem scaled_start(Problem P, double scale) {
    for (double& v : P.x0) v *= scale;
    return P;
}

}  // namespace nlproblems
}  // namespace absla

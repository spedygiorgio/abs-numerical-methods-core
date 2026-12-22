// forward_ad.hpp - a minimal FORWARD-MODE AUTOMATIC DIFFERENTIATION, enough to give the nonlinear
// least-squares solver exact directional derivatives without writing them by hand.
//
// A Dual number (v, d) carries a value and its derivative along a chosen direction.  Every
// operation applies the usual rule, e.g. (a, a') * (b, b') = (a b, a' b + a b').  Running a program
// once on x + direction therefore returns f(x) and J(x) * direction, exact to rounding, at about
// twice the cost of f.  That product is precisely what the ABS sweeps of
// nonlinear_least_squares.hpp ask for.
//
// Usage: write the residuals once, for a generic number type,
//     auto P = make_least_squares_problem(m, n, [=](const auto* x, auto* r) {
//         for (int i = 0; i < m; ++i) r[i] = x[0] * exp(-x[1] * t[i]) - y[i];
//     });
// (call exp, log, ... without std::, so that the Dual versions are found too).
#pragma once
#include <cmath>
#include <vector>

#include "nonlinear_least_squares.hpp"

namespace absla {

struct Dual {
    double v = 0.0;  // value
    double d = 0.0;  // derivative along the chosen direction
    Dual() = default;
    Dual(double value) : v(value) {}                       // a constant: derivative 0
    Dual(double value, double deriv) : v(value), d(deriv) {}
};

inline Dual operator-(Dual a) { return {-a.v, -a.d}; }
inline Dual operator+(Dual a, Dual b) { return {a.v + b.v, a.d + b.d}; }
inline Dual operator-(Dual a, Dual b) { return {a.v - b.v, a.d - b.d}; }
inline Dual operator*(Dual a, Dual b) { return {a.v * b.v, a.d * b.v + a.v * b.d}; }
inline Dual operator/(Dual a, Dual b) {
    const double q = a.v / b.v;
    return {q, (a.d - q * b.d) / b.v};
}
inline Dual& operator+=(Dual& a, Dual b) { return a = a + b; }
inline Dual& operator-=(Dual& a, Dual b) { return a = a - b; }
inline Dual& operator*=(Dual& a, Dual b) { return a = a * b; }

// Inside namespace absla the overloads below would hide the ordinary functions for double.
using std::atan;
using std::cos;
using std::exp;
using std::log;
using std::sin;
using std::sqrt;
inline Dual exp(Dual a) { const double e = std::exp(a.v); return {e, e * a.d}; }
inline Dual log(Dual a) { return {std::log(a.v), a.d / a.v}; }
inline Dual sqrt(Dual a) { const double s = std::sqrt(a.v); return {s, 0.5 * a.d / s}; }
inline Dual sin(Dual a) { return {std::sin(a.v), std::cos(a.v) * a.d}; }
inline Dual cos(Dual a) { return {std::cos(a.v), -std::sin(a.v) * a.d}; }
inline Dual atan(Dual a) { return {std::atan(a.v), a.d / (1.0 + a.v * a.v)}; }

// The plain value, whatever the number type (for tests such as "if (value_of(x) > 0)").
inline double value_of(double a) { return a; }
inline double value_of(Dual a) { return a.v; }

// Builds the solver's problem from a generic residual function  fun(const T* x, T* r).
template <class Fun>
LeastSquaresProblem make_least_squares_problem(std::size_t m, std::size_t n, Fun fun) {
    LeastSquaresProblem p;
    p.m = m;
    p.n = n;
    p.f = [fun](const Vector& x, Vector& r) { fun(x.data(), r.data()); };
    p.jvp = [fun, m, n](const Vector& x, const Vector& dir, Vector& out) {
        std::vector<Dual> xd(n), rd(m);
        for (std::size_t j = 0; j < n; ++j) xd[j] = Dual(x[j], dir[j]);
        fun(static_cast<const Dual*>(xd.data()), rd.data());
        for (std::size_t i = 0; i < m; ++i) out[i] = rd[i].d;
    };
    return p;
}

}  // namespace absla

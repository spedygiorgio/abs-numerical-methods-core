// nonlinear_difference.hpp - DISCRETIZED nonlinear ABS methods for F(x) = 0: no derivatives, about half of
// the function values of a Newton method with finite differences.
//
// Source: A. Galantai, E. Spedicato, "ABS methods for nonlinear systems of algebraic equations",
// University of Bergamo working paper 2007 (https://hdl.handle.net/10446/329), section 5.2:
//   N4  the class of Schmidt and Hoyer (1977), which contains Brown's and Brent's methods;
//   N5  the discretized ABS class of Jeney (1990-91);
//   N6  the multistep form of N5 (Jeney 1997; for N4: Hoyer 1981).
// The papers of Jeney, Schmidt and Hoyer are not available to us: the survey's text is the source.
//
// ------------------------------------------------------------------------------------------------
// THE IDEA
// ------------------------------------------------------------------------------------------------
// At step k the ABS sweep needs only H_k a_k, where a_k = grad f_k(y_k), and H_k has just m-k+1
// useful rows r_k, ..., r_m: the others were annihilated by the previous steps.  The component of
// H_k a_k along row r_j is the derivative of f_k in the direction r_j, so one difference gives it:
//
//        a_kj = ( f_k(y_k + h r_j) - f_k(y_k) ) / h,        j = k, ..., m.
//
// In total m(m+1)/2 differences per sweep instead of the m^2 of a discretized Newton method.
// With the vector a = (a_kk, ..., a_km) every method chooses z and w and does (N5)
//
//        p = H_k^T z,   sigma = z^T a,   y_{k+1} = y_k - f_k(y_k) / sigma * p,
//        H_{k+1} = H_k - a w^T H_k / (w^T a),          after which one row is no longer needed.
//
// Schmidt and Hoyer (N4) write the same thing with a matrix R_k whose columns are the r_j and an
// invertible matrix P with P^T a = sigma e_1:  R_{k+1} = R_k P, p = its first column.
//
// DifferenceChoice:
//   ImplicitLU   z = w = e_q, the unit vector of the largest |a_q|.  In N4: P = elementary Gauss
//                matrix.  This is BROWN's method.
//   Householder  P = Householder reflection.  The r_j stay orthonormal and p is the Huang
//                direction.  This is BRENT's method; it belongs to N4.
//   Projection   z = w = a.  A member of N5 with no name in the survey: H_{k+1} = (I - a a^T/a^T a) H_k.
//                In exact arithmetic with H_k orthonormal it starts like Huang, but one row is dropped after
//                each step and the remaining ones are not orthonormal, so the methods differ from k = 2.
//
// The rows may be exchanged so that the largest |a_q| comes first (`pivoting`).  In the terms of
// the survey this is a permutation of the initial matrix H_1; without it the methods are the
// literal N5 of the paper and may divide by a tiny number.
//
// nonlinear.hpp already offers the first two with Derivatives::ReducedFiniteDifference and a fixed
// relative step.  New here: the survey's rules for h, the third choice, and the multistep form.
//
// THE STEP h.  The theory asks for a step that goes to zero with the error, otherwise the
// convergence is only linear.  The survey quotes 0 < |h| <= ||F(x_i)|| and |h| <= ||x_i - x_{i-1}||^2.
//   DifferenceStep::Fixed         h = sqrt(noise) * max(1, ||x||), the usual choice
//   DifferenceStep::Residual      h = min(cap, factor * ||F(x_i)||)
//   DifferenceStep::PreviousStep  h = min(cap, factor * ||x_i - x_{i-1}||^2)
// The last two are never allowed below the fixed step, because of rounding: with a value of f known
// to a relative accuracy `noise`, the error of a difference is about noise/h + h.  `noise` is the
// rounding unit for ordinary functions; set it higher when f comes from a simulation or from
// single precision code.
//
// THE MULTISTEP FORM (N6).  After the sweep the directions p_k and the numbers sigma_k are kept and
// used for `extra_steps` = t more sweeps, which need m values of f each.  Order t + 2.
#pragma once
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>
#include <vector>

#include "matrix.hpp"
#include "nonlinear.hpp"
#include "nonlinear_multistep.hpp"

namespace absla {

enum class DifferenceChoice { ImplicitLU, Householder, Projection };
enum class DifferenceStep { Fixed, Residual, PreviousStep };

struct DifferenceOptions {
    DifferenceChoice choice = DifferenceChoice::ImplicitLU;
    int extra_steps = 0;          // t: additional sweeps with the same directions (N6)
    bool pivoting = true;         // false: the literal N5 (not used by Householder)
    DifferenceStep step = DifferenceStep::Fixed;
    double step_factor = 1.0;     // the constant in the two rules of the survey
    double step_cap = 1e-3;       // largest h, relative to max(1, ||x||)
    double noise = 2.220446049250313e-16;  // relative accuracy of the values of f
};

namespace detail_nl {

struct StoredDirection {  // what N6 remembers of step k
    std::size_t equation;
    Vector p;
    double sigma;
};

// One sweep of N4 / N5 with step h: moves y and records the directions.  False if the values are
// not finite.
inline bool difference_sweep(Evaluator& ev, Vector& y, double h, const DifferenceOptions& d,
                             std::vector<StoredDirection>& kept) {
    const std::size_t n = y.size();
    NonlinearStats& st = ev.st;
    kept.clear();
    std::vector<Vector> R(n);  // the rows of H still in use
    for (std::size_t j = 0; j < n; ++j) R[j] = unit(n, j);
    Vector a, p(n), point(n);
    double largest = 0.0;      // largest |a_j| met in this sweep, the scale of the dependence test
    for (std::size_t k = 0; k < n; ++k) {
        const std::size_t m = R.size();
        const double fk = ev.f(k, y);
        if (!std::isfinite(fk)) return false;
        a.assign(m, 0.0);
        std::size_t q = 0;     // position of the largest |a_j|
        for (std::size_t j = 0; j < m; ++j) {
            for (std::size_t i = 0; i < n; ++i) point[i] = y[i] + h * R[j][i];
            a[j] = (ev.f(k, point) - fk) / h;
            ++st.partial_derivatives;
            if (!std::isfinite(a[j])) return false;
            if (std::fabs(a[j]) > std::fabs(a[q])) q = j;
        }
        st.multiplications += static_cast<long long>(m * n);
        largest = std::max(largest, m ? std::fabs(a[q]) : 0.0);
        if (m == 0 || std::fabs(a[q]) <= ev.opt.dep_tol * largest) {
            // f_k does not change along any free direction: the equation depends on the previous ones
            ++st.dependent_rows;
            continue;
        }
        double sigma = 0.0;
        if (d.choice != DifferenceChoice::Householder) {
            if (d.pivoting) { std::swap(a[0], a[q]); std::swap(R[0], R[q]); }
            if (a[0] == 0.0 && d.choice == DifferenceChoice::ImplicitLU) return false;  // no pivoting: breakdown
        }
        switch (d.choice) {
            case DifferenceChoice::ImplicitLU:
                p = R[0];
                sigma = a[0];
                for (std::size_t j = 1; j < m; ++j) {
                    const double c = a[j] / sigma;
                    for (std::size_t i = 0; i < n; ++i) R[j][i] -= c * p[i];
                }
                break;
            case DifferenceChoice::Projection:
                p.assign(n, 0.0);
                for (std::size_t j = 0; j < m; ++j)
                    for (std::size_t i = 0; i < n; ++i) p[i] += a[j] * R[j][i];
                sigma = dot(a, a);
                for (std::size_t j = 1; j < m; ++j) {
                    const double c = a[j] / sigma;
                    for (std::size_t i = 0; i < n; ++i) R[j][i] -= c * p[i];
                }
                st.multiplications += static_cast<long long>(m * n + m);
                break;
            case DifferenceChoice::Householder: {
                // Reflection I - 2 v v^T / v^T v with v = a + sign(a_1) ||a|| e_1: it maps a to
                // sigma e_1, sigma = -sign(a_1) ||a||.  New rows = reflection * old rows.
                sigma = a[0] >= 0.0 ? -norm(a) : norm(a);
                Vector v = a, Rv(n, 0.0);
                v[0] -= sigma;
                const double vv = dot(v, v);
                for (std::size_t j = 0; j < m; ++j)
                    for (std::size_t i = 0; i < n; ++i) Rv[i] += v[j] * R[j][i];
                for (std::size_t j = 0; j < m; ++j) {
                    const double c = 2.0 * v[j] / vv;
                    for (std::size_t i = 0; i < n; ++i) R[j][i] -= c * Rv[i];
                }
                p = R[0];
                st.multiplications += static_cast<long long>(m * n + 3 * m);
                break;
            }
        }
        st.multiplications += static_cast<long long>(m * n + n);
        const double step = fk / sigma;
        for (std::size_t i = 0; i < n; ++i) y[i] -= step * p[i];
        R.erase(R.begin());
        kept.push_back({k, p, sigma});
    }
    return true;
}

}  // namespace detail_nl

// ------------------------------------------------------------------------------------------------
// N4 / N5 (extra_steps = 0) and N6 (extra_steps > 0).  sys.grad is never used.  The stopping rules
// and opt.line_search are those of solve_nonlinear.
// ------------------------------------------------------------------------------------------------
inline NonlinearResult solve_difference_abs(const NonlinearSystem& sys, Vector x0, DifferenceOptions d = {},
                                            NonlinearOptions opt = {}, bool keep_iterates = false) {
    using namespace detail_nl;
    if (sys.n == 0 || x0.size() != sys.n || !sys.f)
        throw std::invalid_argument("solve_difference_abs: inconsistent system / starting point");
    if (!(d.noise > 0.0 && d.step_factor > 0.0 && d.step_cap > 0.0) || d.extra_steps < 0)
        throw std::invalid_argument("solve_difference_abs: noise, step_factor, step_cap must be > 0, extra_steps >= 0");
    NonlinearStats st;
    Evaluator ev(sys, opt, st);
    std::vector<StoredDirection> kept;
    double last_move = -1.0;  // ||x_i - x_{i-1}||, unknown in the first iteration
    return drive(
        ev, std::move(x0), opt, keep_iterates,
        [&](Vector& x, const Vector& Fx) {
            const double size = std::max(1.0, inf_norm(x));
            const double least = std::sqrt(d.noise) * size, cap = std::max(least, d.step_cap * size);
            double h = least;
            if (d.step == DifferenceStep::Residual) h = d.step_factor * inf_norm(Fx);
            if (d.step == DifferenceStep::PreviousStep) h = last_move < 0.0 ? cap : d.step_factor * last_move * last_move;
            h = std::min(cap, std::max(least, h));
            if (!difference_sweep(ev, x, h, d, kept)) return false;
            for (int t = 0; t < d.extra_steps; ++t)
                for (const StoredDirection& s : kept) {
                    const double step = ev.f(s.equation, x) / s.sigma;
                    for (std::size_t i = 0; i < x.size(); ++i) x[i] -= step * s.p[i];
                    st.multiplications += static_cast<long long>(x.size() + 1);
                }
            return true;
        },
        [&](const Vector& xold, const Vector&, const Vector& x, const Vector&) {
            last_move = 0.0;
            for (std::size_t i = 0; i < x.size(); ++i) last_move = std::max(last_move, std::fabs(x[i] - xold[i]));
        });
}

}  // namespace absla

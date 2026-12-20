// absla.hpp - Header-only C++17 implementation of ABS (Abaffy-Broyden-Spedicato)
// algorithms for linear systems Ax = b (A is m x n, any m, n).
//
// Unscaled ABS class (Abaffy, Broyden, Spedicato 1984):
//   H_1 = I (n x n), x_1 arbitrary
//   for i = 1..m:
//     s_i = H_i a_i,  r_i = a_i^T x_i - b_i
//     if s_i == 0: row i depends on rows 1..i-1; if r_i == 0 skip, else incompatible
//     p_i     = H_i^T z_i
//     x_{i+1} = x_i - r_i / (a_i^T p_i) * p_i
//     H_{i+1} = H_i - (H_i a_i)(w_i^T H_i) / (w_i^T H_i a_i)
//
// Choices of the parameters z_i, w_i give the classic subclasses:
//   ImplicitLU            z_i = w_i = e_i           (Abaffy-Spedicato implicit LU)
//   ImplicitLUColPivot    z_i = w_i = e_k, k = argmax |s_i(k)| over unused k
//   Huang                 z_i = w_i = a_i           (minimum-norm solution, H symmetric)
//   ModifiedHuang         as Huang, with p_i = H_i(H_i a_i) and H updated with p_i
//                         (re-projection, much better numerical stability)
//
// References: see papers/ in this repository (arXiv math/0105056, math/0105074,
// math/0105167, astro-ph/0209241).
#pragma once
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <memory>
#include <string>
#include <stdexcept>
#include <vector>

namespace absla {

struct Matrix {
    std::size_t rows = 0, cols = 0;
    std::vector<double> data;  // row-major
    Matrix() = default;
    Matrix(std::size_t r, std::size_t c, double v = 0.0) : rows(r), cols(c), data(r * c, v) {}
    static Matrix identity(std::size_t n) {
        Matrix I(n, n);
        for (std::size_t i = 0; i < n; ++i) I(i, i) = 1.0;
        return I;
    }
    double& operator()(std::size_t i, std::size_t j) { return data[i * cols + j]; }
    double operator()(std::size_t i, std::size_t j) const { return data[i * cols + j]; }
    const double* row(std::size_t i) const { return &data[i * cols]; }
};

using Vector = std::vector<double>;

enum class Method { ImplicitLU, ImplicitLUColPivot, Huang, ModifiedHuang };

struct Options {
    double dep_tol = 1e-10;   // row i is dependent if ||H_i a_i|| <= dep_tol * ||a_i||
    double res_tol = 1e-8;    // dependent row is compatible if |r_i| <= res_tol * (|b_i| + ||a_i|| ||x_i||)
};

struct Result {
    Vector x;                     // solution (min-norm for Huang methods, x_1 = 0)
    std::size_t rank = 0;         // number of independent rows found
    std::vector<std::size_t> dependent_rows;  // compatible, linearly dependent rows
    bool compatible = true;       // false if an incompatible row was found
    std::size_t failed_row = 0;   // first incompatible row (valid if !compatible)
    Matrix H;                     // final Abaffian; its rows span null(A)^T
};

namespace detail {
inline double dot(const double* a, const double* b, std::size_t n) {
    double s = 0.0;
    for (std::size_t k = 0; k < n; ++k) s += a[k] * b[k];
    return s;
}
inline double norm(const double* a, std::size_t n) { return std::sqrt(dot(a, a, n)); }
}  // namespace detail

inline Result solve(const Matrix& A, const Vector& b, Method method, Options opt = {},
                    Vector x0 = {}) {
    const std::size_t m = A.rows, n = A.cols;
    if (b.size() != m) throw std::invalid_argument("absla::solve: size of b != rows of A");
    Result res;
    res.x = x0.empty() ? Vector(n, 0.0) : std::move(x0);
    if (res.x.size() != n) throw std::invalid_argument("absla::solve: size of x0 != cols of A");
    Matrix H = Matrix::identity(n);
    std::vector<char> used(n, 0);  // for implicit LU: pivot indices already used
    Vector s(n), p(n), q(n);
    std::size_t next_unit = 0;

    for (std::size_t i = 0; i < m; ++i) {
        const double* a = A.row(i);
        // s = H a
        for (std::size_t r = 0; r < n; ++r) s[r] = detail::dot(H.row(r), a, n);
        const double ri = detail::dot(a, res.x.data(), n) - b[i];
        const double na = detail::norm(a, n);
        double ns = detail::norm(s.data(), n);
        if (method == Method::ModifiedHuang) {
            // re-projection p = H (H a); its norm is the reliable dependency measure
            for (std::size_t r = 0; r < n; ++r) p[r] = detail::dot(H.row(r), s.data(), n);
            ns = detail::norm(p.data(), n);
        }
        // once rank == n, H = 0 in exact arithmetic: every further row is dependent
        if (res.rank == n || ns <= opt.dep_tol * std::max(na, 1e-300)) {
            const double scale = std::fabs(b[i]) + na * detail::norm(res.x.data(), n);
            if (std::fabs(ri) <= opt.res_tol * std::max(scale, 1e-300)) {
                res.dependent_rows.push_back(i);
                continue;
            }
            res.compatible = false;
            res.failed_row = i;
            break;
        }
        // choose w (= z) and compute p = H^T z, q = H^T w
        switch (method) {
            case Method::ImplicitLU:
            case Method::ImplicitLUColPivot: {
                std::size_t k;
                if (method == Method::ImplicitLU) {
                    // first unused index with nonzero s_k (no pivoting unless forced)
                    while (next_unit < n && used[next_unit]) ++next_unit;
                    k = next_unit;
                    if (std::fabs(s[k]) <= opt.dep_tol * na) {
                        // zero pivot: fall back to largest available (implicit LU breaks down otherwise)
                        double best = -1;
                        for (std::size_t j = 0; j < n; ++j)
                            if (!used[j] && std::fabs(s[j]) > best) best = std::fabs(s[j]), k = j;
                    }
                } else {
                    double best = -1;
                    k = 0;
                    for (std::size_t j = 0; j < n; ++j)
                        if (!used[j] && std::fabs(s[j]) > best) best = std::fabs(s[j]), k = j;
                }
                used[k] = 1;
                for (std::size_t c = 0; c < n; ++c) p[c] = H(k, c);  // p = H^T e_k
                q = p;
                break;
            }
            case Method::Huang:
                p = s;  // H symmetric: H^T a = H a
                q = p;
                break;
            case Method::ModifiedHuang:
                q = p;  // p already computed above
                break;
        }
        const double ap = detail::dot(a, p.data(), n);
        const double alpha = ri / ap;
        for (std::size_t c = 0; c < n; ++c) res.x[c] -= alpha * p[c];
        // H <- H - s q^T / (q^T a)   (q = H^T w, so w^T H a = q^T a)
        // modified Huang: H <- H - p p^T / p^T p (keeps H an orthogonal projector)
        const double qa = (method == Method::ModifiedHuang) ? detail::dot(p.data(), p.data(), n)
                                                            : detail::dot(q.data(), a, n);
        const Vector& u = (method == Method::ModifiedHuang) ? p : s;  // H a (re-projected for MH)
        for (std::size_t r = 0; r < n; ++r) {
            const double f = u[r] / qa;
            if (f == 0.0) continue;
            double* Hr = &H.data[r * n];
            for (std::size_t c = 0; c < n; ++c) Hr[c] -= f * q[c];
        }
        ++res.rank;
    }
    res.H = std::move(H);
    return res;
}

// ---------------------------------------------------------------------------
// The general (scaled) ABS class, fully parametric.
//
// Scaled ABS algorithm (Abaffy, Broyden, Spedicato; see astro-ph/0209241, sec. 2):
//   (A) x_1 arbitrary, H_1 nonsingular arbitrary
//   (B) v_i in R^m (linearly independent of v_1..v_{i-1}),  s_i = H_i A^T v_i,
//       tau_i = v_i^T (A x_i - b).  If s_i = 0: redundant if tau_i = 0, else incompatible.
//   (C) p_i = H_i^T z_i            with v_i^T A p_i != 0
//   (D) x_{i+1} = x_i - tau_i / (v_i^T A p_i) * p_i
//   (E) H_{i+1} = H_i - s_i w_i^T H_i / (w_i^T s_i)   with w_i^T s_i != 0
// Every choice of (H_1, v_i, z_i, w_i) is a different method. The basic ABS
// class is v_i = e_i. Known subclasses:
//   v_i = e_i                 basic class (implicit LU, Huang, implicit Gram-Schmidt, ...)
//   v_i = p_i                 conjugate direction subclass (Cholesky, Hestenes-Stiefel, Lanczos)
//   v_i = A p_i               orthogonally scaled subclass (implicit QR, GMRES, CR)
// The callbacks below receive the full current state, so z_i, w_i, v_i may depend
// on anything computed so far (e.g. pivoting on s_i).
// This is a reference implementation: clarity over speed (O(m n^2 + m^2 n)).
// ---------------------------------------------------------------------------

struct State {
    std::size_t i;        // 0-based step (equation) index
    const Matrix& A;
    const Vector& b;
    const Matrix& H;      // current Abaffian H_i
    const Vector& x;      // current iterate x_i
    const Vector& r;      // current residual A x_i - b
    const Vector& s;      // s_i = H_i A^T v_i (empty when not yet computed)
    const Vector& p;      // p_i (empty when not yet computed)
};
using ParamFn = std::function<Vector(const State&)>;

struct Parameters {
    Matrix H1;               // empty -> identity
    ParamFn v;               // scaling vector in R^m; empty -> e_i (basic ABS class)
    ParamFn z;               // in R^n; required
    ParamFn w;               // in R^n; empty -> same as z
    bool v_depends_on_p = false;  // true for v_i = p_i or v_i = A p_i: p_i is computed first
                                  // (then z cannot use s), and v sees state.p
    std::string name = "custom";
};

struct GenericResult {
    Vector x;
    std::size_t rank = 0;
    std::vector<std::size_t> dependent_steps;
    bool compatible = true;
    std::size_t failed_step = 0;
    bool breakdown = false;      // a parameter condition (v^T A p != 0 or w^T s != 0) failed
    std::string message;
    Matrix H;
    std::vector<Vector> P;       // search directions p_i actually used
};

// Unit vector e_k in R^n.
inline Vector unit(std::size_t n, std::size_t k) {
    Vector e(n, 0.0);
    e[k] = 1.0;
    return e;
}

inline GenericResult solve_generic(const Matrix& A, const Vector& b, const Parameters& prm,
                                   Options opt = {}, Vector x0 = {},
                                   std::size_t max_steps = 0) {
    using detail::dot;
    using detail::norm;
    const std::size_t m = A.rows, n = A.cols;
    if (b.size() != m) throw std::invalid_argument("absla::solve_generic: size of b != rows of A");
    if (!prm.z) throw std::invalid_argument("absla::solve_generic: parameter z is required");
    GenericResult res;
    res.x = x0.empty() ? Vector(n, 0.0) : std::move(x0);
    Matrix H = prm.H1.rows ? prm.H1 : Matrix::identity(n);
    if (H.rows != n || H.cols != n) throw std::invalid_argument("absla::solve_generic: H1 must be n x n");
    const std::size_t steps = max_steps ? max_steps : m;
    Vector r(m), s, p, v, u(n), z, w, q(n);

    auto HT_times = [&](const Vector& y) {  // H^T y
        Vector out(n, 0.0);
        for (std::size_t k = 0; k < n; ++k) {
            const double yk = y[k];
            if (yk == 0.0) continue;
            const double* Hk = H.row(k);
            for (std::size_t c = 0; c < n; ++c) out[c] += yk * Hk[c];
        }
        return out;
    };

    for (std::size_t i = 0; i < steps; ++i) {
        for (std::size_t k = 0; k < m; ++k) r[k] = dot(A.row(k), res.x.data(), n) - b[k];
        s.clear();
        p.clear();
        if (prm.v_depends_on_p) {
            z = prm.z(State{i, A, b, H, res.x, r, s, p});
            p = HT_times(z);
            v = prm.v(State{i, A, b, H, res.x, r, s, p});
        } else {
            v = prm.v ? prm.v(State{i, A, b, H, res.x, r, s, p}) : unit(m, i);
        }
        if (v.size() != m) throw std::invalid_argument("absla::solve_generic: v must have size m");
        // u = A^T v, s = H u, tau = v^T r
        std::fill(u.begin(), u.end(), 0.0);
        for (std::size_t k = 0; k < m; ++k)
            if (v[k] != 0.0)
                for (std::size_t c = 0; c < n; ++c) u[c] += v[k] * A(k, c);
        s.assign(n, 0.0);
        for (std::size_t k = 0; k < n; ++k) s[k] = dot(H.row(k), u.data(), n);
        const double tau = dot(v.data(), r.data(), m);
        const double nu = norm(u.data(), n);
        if (res.rank == n || norm(s.data(), n) <= opt.dep_tol * std::max(nu, 1e-300)) {
            const double scale = norm(v.data(), m) * norm(b.data(), m) + nu * norm(res.x.data(), n);
            if (std::fabs(tau) <= opt.res_tol * std::max(scale, 1e-300)) {
                res.dependent_steps.push_back(i);
                continue;
            }
            res.compatible = false;
            res.failed_step = i;
            res.message = "incompatible system";
            break;
        }
        if (!prm.v_depends_on_p) {
            z = prm.z(State{i, A, b, H, res.x, r, s, p});
            p = HT_times(z);
        }
        const double vAp = dot(u.data(), p.data(), n);  // v^T A p = (A^T v)^T p
        if (std::fabs(vAp) <= 1e-14 * nu * norm(p.data(), n)) {
            res.breakdown = true; res.failed_step = i;
            res.message = "condition v_i^T A p_i != 0 violated (bad choice of z_i)";
            break;
        }
        const double alpha = tau / vAp;
        for (std::size_t c = 0; c < n; ++c) res.x[c] -= alpha * p[c];
        w = prm.w ? prm.w(State{i, A, b, H, res.x, r, s, p}) : z;
        q = HT_times(w);                          // q = H^T w
        const double ws = dot(w.data(), s.data(), n);  // w^T H A^T v
        if (std::fabs(ws) <= 1e-14 * norm(w.data(), n) * norm(s.data(), n)) {
            res.breakdown = true; res.failed_step = i;
            res.message = "condition w_i^T H_i A^T v_i != 0 violated (bad choice of w_i)";
            break;
        }
        for (std::size_t k = 0; k < n; ++k) {
            const double f = s[k] / ws;
            if (f == 0.0) continue;
            double* Hk = &H.data[k * n];
            for (std::size_t c = 0; c < n; ++c) Hk[c] -= f * q[c];
        }
        res.P.push_back(p);
        ++res.rank;
    }
    res.H = std::move(H);
    return res;
}

// ---- Ready-made parameter choices (named subclasses / algorithms) ----------
namespace params {

// Implicit LU (basic class): z_i = w_i = e_i.  (Abaffy-Spedicato)
inline Parameters implicit_lu() {
    Parameters P;
    P.name = "implicit LU";
    P.z = [](const State& st) { return unit(st.A.cols, std::min(st.i, st.A.cols - 1)); };
    return P;
}
// Implicit LU with column pivoting: z_i = w_i = e_k, k = argmax |s_i(k)| over unused k.
inline Parameters implicit_lu_pivot() {
    Parameters P;
    P.name = "implicit LU, column pivoting";
    auto used = std::make_shared<std::vector<char>>();
    P.z = [used](const State& st) {
        if (used->size() != st.A.cols) used->assign(st.A.cols, 0);
        std::size_t k = 0; double best = -1;
        for (std::size_t j = 0; j < st.A.cols; ++j)
            if (!(*used)[j] && std::fabs(st.s[j]) > best) best = std::fabs(st.s[j]), k = j;
        (*used)[k] = 1;
        return unit(st.A.cols, k);
    };
    return P;
}
// Huang: z_i = w_i = a_i (basic class); gives the minimum Euclidean norm solution.
inline Parameters huang() {
    Parameters P;
    P.name = "Huang";
    P.z = [](const State& st) { return Vector(st.A.row(st.i), st.A.row(st.i) + st.A.cols); };
    return P;
}
// Conjugate direction subclass, ABS Cholesky: v_i = p_i, z_i = w_i = e_i (A symmetric pos. def.).
inline Parameters abs_cholesky() {
    Parameters P;
    P.name = "conjugate direction (ABS Cholesky)";
    P.v_depends_on_p = true;
    P.z = [](const State& st) { return unit(st.A.cols, st.i); };
    P.v = [](const State& st) { return st.p; };
    return P;
}
// Orthogonally scaled subclass, implicit QR: v_i = A p_i, z_i = w_i = e_i.
// Works for m >= n (full column rank); with m > n it returns the least-squares solution
// after n steps.
inline Parameters implicit_qr() {
    Parameters P;
    P.name = "orthogonally scaled (implicit QR)";
    P.v_depends_on_p = true;
    P.z = [](const State& st) { return unit(st.A.cols, std::min(st.i, st.A.cols - 1)); };
    P.v = [](const State& st) {
        Vector v(st.A.rows);
        for (std::size_t k = 0; k < st.A.rows; ++k) v[k] = detail::dot(st.A.row(k), st.p.data(), st.A.cols);
        return v;
    };
    return P;
}

}  // namespace params

// ---------------------------------------------------------------------------
// Optimally stable subclass: v_i = A^{-T} p_i (Spedicato-Huang).
//
// The inverse never appears. With H_1 = I and parameters chosen in the range of A^T,
//   z_i = A^T t_i,  w_i = A^T u_i     (t_i, u_i in R^m chosen by the user),
// every search vector is p_i = A^T y_i, so v_i = A^{-T} p_i = y_i is known.
// We track an m x m matrix T_i with H_i^T A^T = A^T T_i:
//   T_1 = I,  T_{i+1} = T_i - (T_i u_i)(A s_i)^T / (w_i^T s_i),
// and get y_i = T_i t_i, v_i = y_i, tau_i = y_i^T r_i, s_i = H_i p_i.
// Search vectors are orthogonal; with x_1 = 0, x_{i+1} is the least-norm vector in
// span(p_1..p_i) consistent with the data, and ||x_i - x*|| decreases monotonically.
// Members: Huang (t_i = e_i), ABS Craig (t_i = r_i, the current residual).
// ---------------------------------------------------------------------------
struct OptimallyStableParameters {
    ParamFn t;              // in R^m: z_i = A^T t_i (required)
    ParamFn u;              // in R^m: w_i = A^T u_i (empty -> u = t)
    std::string name = "optimally stable (custom)";
};

inline GenericResult solve_optimally_stable(const Matrix& A, const Vector& b,
                                            const OptimallyStableParameters& prm,
                                            Options opt = {}, std::size_t max_steps = 0) {
    using detail::dot;
    using detail::norm;
    const std::size_t m = A.rows, n = A.cols;
    if (b.size() != m) throw std::invalid_argument("absla::solve_optimally_stable: size of b != rows of A");
    if (!prm.t) throw std::invalid_argument("absla::solve_optimally_stable: parameter t is required");
    GenericResult res;
    res.x.assign(n, 0.0);
    Matrix H = Matrix::identity(n);
    Matrix T = Matrix::identity(m);
    const std::size_t steps = max_steps ? max_steps : m;
    Vector r(m), s, p, empty;

    auto AT = [&](const Vector& y) {  // A^T y
        Vector out(n, 0.0);
        for (std::size_t k = 0; k < m; ++k)
            if (y[k] != 0.0)
                for (std::size_t c = 0; c < n; ++c) out[c] += y[k] * A(k, c);
        return out;
    };
    auto Tmul = [&](const Vector& t) {  // T t
        Vector out(m);
        for (std::size_t k = 0; k < m; ++k) out[k] = dot(T.row(k), t.data(), m);
        return out;
    };

    for (std::size_t i = 0; i < steps; ++i) {
        for (std::size_t k = 0; k < m; ++k) r[k] = dot(A.row(k), res.x.data(), n) - b[k];
        Vector t = prm.t(State{i, A, b, H, res.x, r, empty, empty});
        if (t.size() != m) throw std::invalid_argument("absla::solve_optimally_stable: t must have size m");
        Vector y = Tmul(t);  // p = A^T y, v = y
        p = AT(y);
        const double np = norm(p.data(), n);
        const double tau = dot(y.data(), r.data(), m);
        const double nz = norm(AT(t).data(), n);
        if (res.rank == n || np <= opt.dep_tol * std::max(nz, 1e-300)) {
            // z_i lies in span of previous directions: no new information
            const double scale = norm(y.data(), m) * norm(b.data(), m) + np * norm(res.x.data(), n);
            if (std::fabs(tau) <= opt.res_tol * std::max(scale, 1e-300)) {
                res.dependent_steps.push_back(i);
                continue;
            }
            res.compatible = false; res.failed_step = i; res.message = "incompatible system";
            break;
        }
        s.assign(n, 0.0);  // s = H A^T v = H p
        for (std::size_t k = 0; k < n; ++k) s[k] = dot(H.row(k), p.data(), n);
        const double vAp = dot(p.data(), p.data(), n);  // v^T A p = p^T p
        const double alpha = tau / vAp;
        for (std::size_t c = 0; c < n; ++c) res.x[c] -= alpha * p[c];
        Vector u = prm.u ? prm.u(State{i, A, b, H, res.x, r, s, p}) : t;
        Vector Tu = Tmul(u);
        Vector q = AT(Tu);  // q = H^T w = A^T T u
        const double ws = dot(AT(u).data(), s.data(), n);
        if (std::fabs(ws) <= 1e-14 * nz * norm(s.data(), n)) {
            res.breakdown = true; res.failed_step = i;
            res.message = "condition w_i^T H_i A^T v_i != 0 violated";
            break;
        }
        for (std::size_t k = 0; k < n; ++k) {
            const double f = s[k] / ws;
            if (f == 0.0) continue;
            double* Hk = &H.data[k * n];
            for (std::size_t c = 0; c < n; ++c) Hk[c] -= f * q[c];
        }
        Vector As(m);
        for (std::size_t k = 0; k < m; ++k) As[k] = dot(A.row(k), s.data(), n);
        for (std::size_t k = 0; k < m; ++k) {
            const double f = Tu[k] / ws;
            if (f == 0.0) continue;
            double* Tk = &T.data[k * m];
            for (std::size_t c = 0; c < m; ++c) Tk[c] -= f * As[c];
        }
        res.P.push_back(p);
        ++res.rank;
    }
    res.H = std::move(H);
    return res;
}

namespace params {
// Huang as a member of the optimally stable subclass: t_i = e_i (z_i = a_i).
inline OptimallyStableParameters os_huang() {
    OptimallyStableParameters P;
    P.name = "optimally stable: Huang (t_i = e_i)";
    P.t = [](const State& st) { return unit(st.A.rows, st.i); };
    return P;
}
// ABS version of Craig's method: t_i = r_i (z_i = A^T r_i, current residual).
inline OptimallyStableParameters craig() {
    OptimallyStableParameters P;
    P.name = "optimally stable: Craig (t_i = r_i)";
    P.t = [](const State& st) { return st.r; };
    return P;
}
}  // namespace params

// Residual 2-norm ||Ax - b||.
inline double residual_norm(const Matrix& A, const Vector& x, const Vector& b) {
    double s = 0.0;
    for (std::size_t i = 0; i < A.rows; ++i) {
        double r = detail::dot(A.row(i), x.data(), A.cols) - b[i];
        s += r * r;
    }
    return std::sqrt(s);
}

}  // namespace absla

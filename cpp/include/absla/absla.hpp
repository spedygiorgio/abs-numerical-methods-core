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
    double res_tol = 1e-8;    // dependent row is compatible if |r_i| <= res_tol * (1 + |b_i|)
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
        const double ns = detail::norm(s.data(), n);
        if (ns <= opt.dep_tol * std::max(na, 1e-300)) {
            if (std::fabs(ri) <= opt.res_tol * (1.0 + std::fabs(b[i]))) {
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
            case Method::ModifiedHuang: {
                for (std::size_t r = 0; r < n; ++r) p[r] = detail::dot(H.row(r), s.data(), n);
                q = p;
                break;
            }
        }
        const double ap = detail::dot(a, p.data(), n);
        const double alpha = ri / ap;
        for (std::size_t c = 0; c < n; ++c) res.x[c] -= alpha * p[c];
        // H <- H - s q^T / (q^T a)   (q = H^T w, so w^T H a = q^T a)
        const double qa = detail::dot(q.data(), a, n);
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

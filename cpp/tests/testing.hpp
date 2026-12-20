// testing.hpp - a minimal test harness and independent REFERENCE solvers for the test-suite.
//
// No external test framework is needed: `check(condition, message)` prints "ok" / "FAIL" and
// counts failures; `finish()` prints the summary and returns the process exit code.
//
// The `ref` namespace contains deliberately simple, classical algorithms (LU with partial pivoting,
// Householder QR) that are used as independent yardsticks for the ABS codes.
#pragma once
#include <cstdio>
#include <random>
#include <string>

#include "absla/absla.hpp"

namespace testing {

inline int failures = 0;
inline int checks = 0;

inline void check(bool condition, const std::string& message) {
    ++checks;
    if (!condition) ++failures;
    std::printf("%s %s\n", condition ? "ok:  " : "FAIL:", message.c_str());
}
inline int finish() {
    std::printf(failures ? "\n%d of %d CHECKS FAILED\n" : "\nall %d checks passed\n",
                failures ? failures : checks, checks);
    return failures ? 1 : 0;
}
inline std::string num(double v) {
    char buf[32];
    std::snprintf(buf, sizeof buf, "%.2e", v);
    return buf;
}

// A random m x n matrix with entries uniform in [-1,1] (reproducible through the seed).
inline absla::Matrix random_matrix(std::size_t m, std::size_t n, unsigned seed) {
    std::mt19937 g(seed);
    std::uniform_real_distribution<double> d(-1, 1);
    absla::Matrix A(m, n);
    for (auto& v : A.data) v = d(g);
    return A;
}
inline absla::Vector random_vector(std::size_t n, unsigned seed) {
    std::mt19937 g(seed);
    std::uniform_real_distribution<double> d(-1, 1);
    absla::Vector v(n);
    for (auto& t : v) t = d(g);
    return v;
}
// A well-conditioned square matrix: random plus a multiple of the identity.
inline absla::Matrix well_conditioned(std::size_t n, unsigned seed, double shift = 4.0) {
    absla::Matrix A = random_matrix(n, n, seed);
    for (std::size_t i = 0; i < n; ++i) A(i, i) += shift;
    return A;
}
// A symmetric positive definite matrix M^T M + I.
inline absla::Matrix spd_matrix(std::size_t n, unsigned seed) {
    absla::Matrix M = random_matrix(n, n, seed);
    absla::Matrix S = absla::matmul(absla::transpose(M), M);
    for (std::size_t i = 0; i < n; ++i) S(i, i) += 1.0;
    return S;
}
inline double max_abs_diff(const absla::Vector& a, const absla::Vector& b) {
    double e = 0;
    for (std::size_t i = 0; i < a.size(); ++i) e = std::max(e, std::fabs(a[i] - b[i]));
    return e;
}

namespace ref {

// Solve the square system A x = b by Gaussian elimination with partial pivoting.
inline absla::Vector lu_solve(absla::Matrix A, absla::Vector b) {
    const std::size_t n = A.rows;
    for (std::size_t k = 0; k < n; ++k) {
        std::size_t piv = k;
        for (std::size_t i = k + 1; i < n; ++i)
            if (std::fabs(A(i, k)) > std::fabs(A(piv, k))) piv = i;
        if (piv != k) {
            for (std::size_t j = 0; j < n; ++j) std::swap(A(k, j), A(piv, j));
            std::swap(b[k], b[piv]);
        }
        for (std::size_t i = k + 1; i < n; ++i) {
            const double f = A(i, k) / A(k, k);
            for (std::size_t j = k; j < n; ++j) A(i, j) -= f * A(k, j);
            b[i] -= f * b[k];
        }
    }
    absla::Vector x(n);
    for (std::size_t i = n; i-- > 0;) {
        double v = b[i];
        for (std::size_t j = i + 1; j < n; ++j) v -= A(i, j) * x[j];
        x[i] = v / A(i, i);
    }
    return x;
}

// Least-squares solution of min ||A x - b|| (A has full column rank, m >= n) by Householder QR.
inline absla::Vector qr_least_squares(absla::Matrix A, absla::Vector b) {
    const std::size_t m = A.rows, n = A.cols;
    for (std::size_t k = 0; k < n; ++k) {
        double nrm = 0;
        for (std::size_t i = k; i < m; ++i) nrm += A(i, k) * A(i, k);
        nrm = std::sqrt(nrm);
        if (nrm == 0) continue;
        const double alpha = (A(k, k) > 0 ? -nrm : nrm);
        absla::Vector v(m, 0.0);
        for (std::size_t i = k; i < m; ++i) v[i] = A(i, k);
        v[k] -= alpha;
        const double vv = absla::dot(v, v);
        if (vv == 0) continue;
        for (std::size_t j = k; j < n; ++j) {  // apply the reflector to the remaining columns
            double t = 0;
            for (std::size_t i = k; i < m; ++i) t += v[i] * A(i, j);
            t = 2 * t / vv;
            for (std::size_t i = k; i < m; ++i) A(i, j) -= t * v[i];
        }
        double t = 0;
        for (std::size_t i = k; i < m; ++i) t += v[i] * b[i];
        t = 2 * t / vv;
        for (std::size_t i = k; i < m; ++i) b[i] -= t * v[i];
    }
    absla::Vector x(n);
    for (std::size_t i = n; i-- > 0;) {
        double v = b[i];
        for (std::size_t j = i + 1; j < n; ++j) v -= A(i, j) * x[j];
        x[i] = v / A(i, i);
    }
    return x;
}

}  // namespace ref
}  // namespace testing

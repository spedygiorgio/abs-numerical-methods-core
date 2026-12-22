// benchmark_implicit_qr.cpp - effect of REPROJECTION on the implicit QR algorithm for least squares
// (implicit_qr.hpp).  Spedicato-Xia (NATO ASI 434, 1994, sec. 5) report that the most accurate ABS
// least-squares code was "a version of the implicit QR algorithm where the reprojection technique
// is applied both to the search and the scaling vectors".
//
// Test problems (x* known):
//   * compatible:   A = U diag(sigma) W^T (m = 4n), sigma from 1 to 1/cond, b = A x*
//   * incompatible: same A, b = A x* + e with e orthogonal to Range(A), ||e|| = 1e-6 ||A x*||
// Reported for each variant: forward error ||x - x*||/||x*||, normal-equation residual
// ||A^T (A x - b)|| / (||A|| ||b||), and the loss of orthogonality of the scaling vectors
// max |v_i^T v_j| / (||v_i|| ||v_j||), and the error obtained when the FACTORS of the run are
// reused for a second right-hand side b2 = A x2* (ImplicitQrResult::solve, MP93 Algorithm 6).  Householder QR (LAPACK dgels when available, otherwise the
// test-suite reference) is the yardstick.  At the end: timing on a 2000 x 1000 random matrix.
#include <chrono>
#include <cstdio>

#include "absla/absla.hpp"
#include "../tests/testing.hpp"
#ifdef HAVE_LAPACKE
#include <lapacke.h>
#endif

using namespace absla;
using Clock = std::chrono::steady_clock;

static Matrix with_condition(std::size_t m, std::size_t n, double cond, unsigned seed) {
    Matrix U = MgsFactorization(testing::random_matrix(m, n, seed)).Q;      // m x n, orthonormal columns
    Matrix W = MgsFactorization(testing::random_matrix(n, n, seed + 1)).Q;
    Matrix A(m, n, 0.0);
    for (std::size_t k = 0; k < n; ++k) {
        const double s = std::pow(cond, -(double)k / (n - 1));
        for (std::size_t i = 0; i < m; ++i) {
            const double u = U(i, k) * s;
            for (std::size_t j = 0; j < n; ++j) A(i, j) += u * W(j, k);
        }
    }
    return A;
}
static double rel_err(const Vector& x, const Vector& y) {
    double a = 0, b = 0;
    for (std::size_t i = 0; i < y.size(); ++i) a += (x[i] - y[i]) * (x[i] - y[i]), b += y[i] * y[i];
    return std::sqrt(a / b);
}
static double ne_res(const Matrix& A, const Vector& x, const Vector& b) {
    Vector r = matvec(A, x);
    for (std::size_t i = 0; i < r.size(); ++i) r[i] -= b[i];
    return norm(matTvec(A, r)) / norm(b);   // ||A|| = 1 for these matrices
}
static Vector householder(const Matrix& A, const Vector& b) {
#ifdef HAVE_LAPACKE
    Vector a = A.data, x = b;
    LAPACKE_dgels(LAPACK_ROW_MAJOR, 'N', A.rows, A.cols, 1, a.data(), A.cols, x.data(), 1);
    x.resize(A.cols);
    return x;
#else
    return testing::ref::qr_least_squares(A, b);
#endif
}

int main() {
    const char* names[4] = {"implicit QR", "  + search reproj.", "  + scaling reproj.", "  + both (Bodon)"};
    const std::size_t n = 60, m = 240;
    for (int kind = 0; kind < 2; ++kind) {
        std::printf("\n%s least squares, m = %zu, n = %zu\n", kind == 0 ? "COMPATIBLE" : "INCOMPATIBLE", m, n);
        std::printf("  %-8s %-20s %10s %12s %12s %14s\n", "cond", "method", "error", "A^T r", "orth. loss", "reuse error");
        for (double cond : {1e4, 1e8, 1e12, 1e14, 1e15}) {
            Matrix A = with_condition(m, n, cond, 11);
            Vector xs = testing::random_vector(n, 12);
            Vector b = matvec(A, xs);
            if (kind == 1) {
                Vector e = testing::random_vector(m, 13);
                Vector pe = matvec(A, householder(A, e));          // projection of e onto Range(A)
                double ne = 0;
                for (std::size_t i = 0; i < m; ++i) e[i] -= pe[i], ne += e[i] * e[i];
                const double scale = 1e-6 * norm(b) / std::sqrt(ne);
                for (std::size_t i = 0; i < m; ++i) b[i] += scale * e[i];
            }
            Vector x2 = testing::random_vector(n, 14);
            Vector b2 = matvec(A, x2);
            Vector xh = householder(A, b);
            std::printf("  %-8.0e %-20s %10.2e %12.2e %12s %14.2e\n", cond, "Householder QR", rel_err(xh, xs), ne_res(A, xh, b), "-",
                        rel_err(householder(A, b2), x2));
            for (int f = 0; f < 4; ++f) {
                ImplicitQrOptions o;
                o.reproject_search = f & 1;
                o.reproject_scaling = f & 2;
                o.dep_tol = 1e-15;
                ImplicitQrResult R = implicit_qr_least_squares(A, b, o);
                std::printf("  %-8s %-20s %10.2e %12.2e %12.2e %14.2e\n", "", names[f], rel_err(R.x, xs), ne_res(A, R.x, b),
                            R.orthogonality_loss(), rel_err(R.solve(b2), x2));
            }
        }
    }
    // ---- timing ----------------------------------------------------------------------------------
    {
        const std::size_t M = 2000, N = 1000;
        Matrix A = testing::random_matrix(M, N, 21);
        Vector b = testing::random_vector(M, 22);
        std::printf("\nTIME, random %zu x %zu\n", M, N);
        auto t0 = Clock::now();
        householder(A, b);
        std::printf("  %-22s %8.3f s\n", "Householder QR", std::chrono::duration<double>(Clock::now() - t0).count());
        for (int f = 0; f < 4; ++f) {
            ImplicitQrOptions o;
            o.reproject_search = f & 1;
            o.reproject_scaling = f & 2;
            t0 = Clock::now();
            implicit_qr_least_squares(A, b, o);
            std::printf("  %-22s %8.3f s\n", names[f], std::chrono::duration<double>(Clock::now() - t0).count());
        }
    }
    return 0;
}

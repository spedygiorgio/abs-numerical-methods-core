// benchmark_modern.cpp - Phase 4: ABS methods against modern, production solvers.
//
// Competitors (both optional, chosen at compile time):
//   * LAPACK / OpenBLAS :  dgesv (LU, partial pivoting), dgels (QR least squares), dgelsd (SVD, min-norm)
//   * Eigen             :  PartialPivLU, HouseholderQR, ColPivHouseholderQR
// Test matrices have a PRESCRIBED condition number:  A = U diag(sigma) V^T  with random orthogonal
// U, V and sigma geometrically spaced from 1 down to 1/cond, so the forward error can be
// compared with the theoretical  cond * eps  law.  The solution x* is known, b = A x*.
//
// Reported: wall time and relative forward error  ||x - x*|| / ||x*||.
// NOTE: absla is a plain scalar C++ library (no BLAS-3 blocking, no SIMD intrinsics) so times are
// only a rough guide; the point of this benchmark is ACCURACY.
#include <chrono>
#include <cstdio>
#include <random>

#include "absla/absla.hpp"
#include "../tests/testing.hpp"
#ifdef HAVE_EIGEN
#include <Eigen/Dense>
#endif
#ifdef HAVE_LAPACKE
#include <lapacke.h>
#endif

using namespace absla;
using Clock = std::chrono::steady_clock;
static double seconds(Clock::time_point t0) { return std::chrono::duration<double>(Clock::now() - t0).count(); }

// Random orthogonal m x m matrix (Gram-Schmidt of a random matrix; twice for accuracy).
static Matrix random_orthogonal(std::size_t n, unsigned seed) {
    MgsFactorization F(testing::random_matrix(n, n, seed));
    return F.Q;
}
// A = U diag(sigma) V^T,  m x n, sigma_i = cond^(-i/(n-1)).  If rank < n the last sigmas are 0.
static Matrix with_condition(std::size_t m, std::size_t n, double cond, unsigned seed, std::size_t rank = 0, Matrix* Vout = nullptr) {
    Matrix U = random_orthogonal(m, seed), V = random_orthogonal(n, seed + 1);
    if (Vout) *Vout = V;
    Matrix A(m, n, 0.0);
    const std::size_t r = rank ? rank : n;
    for (std::size_t k = 0; k < r; ++k) {
        const double s = std::pow(cond, -(double)k / std::max<std::size_t>(r - 1, 1));
        for (std::size_t i = 0; i < m; ++i) {
            const double u = U(i, k) * s;
            for (std::size_t j = 0; j < n; ++j) A(i, j) += u * V(j, k);
        }
    }
    return A;
}
static double rel_err(const Vector& x, const Vector& xs) {
    double a = 0, b = 0;
    for (std::size_t i = 0; i < xs.size(); ++i) a += (x[i] - xs[i]) * (x[i] - xs[i]), b += xs[i] * xs[i];
    return std::sqrt(a / b);
}
template <class F> static void run(const char* name, F f, const Vector& xs) {
    auto t0 = Clock::now();
    Vector x;
    try { x = f(); } catch (...) { std::printf("  %-26s failed\n", name); return; }
    const double t = seconds(t0);
    std::printf("  %-26s %9.4f s   rel.err %.2e\n", name, t, rel_err(x, xs));
}

int main(int argc, char** argv) {
    const std::size_t n = argc > 1 ? std::atoi(argv[1]) : 300;
    // ------------------------------------------------------------------ square systems
    for (double cond : {1e2, 1e6, 1e10, 1e14}) {
        Matrix A = with_condition(n, n, cond, 1);
        Vector xs = testing::random_vector(n, 3), b = matvec(A, xs);
        std::printf("\nSQUARE %zux%zu, cond = %.0e\n", n, n, cond);
        run("ABS compact LX", [&] { return solve_implicit(A, b).x; }, xs);
        run("ABS blocked LX (24)", [&] { return solve_implicit_blocked(A, b).x; }, xs);
        run("ABS LX + 2 refinements", [&] {
            GenericResult h = solve_generic(A, b, params::implicit_lu_pivot());   // keeps P, V, U for refinement
            refine(A, b, h, 2);
            return h.x;
        }, xs);
        run("ABS compact LX, auto_tol", [&] { ImplicitOptions o; o.dep_tol = auto_tol; return solve_implicit(A, b, o).x; }, xs);
        run("ABS implicit QR (reproj.)", [&] { Options o; o.reprojections = 1; return solve_generic(A, b, params::implicit_qr(), o).x; }, xs);
        run("ABS optimally stable Huang", [&] { return solve_optimally_stable(A, b, params::os_huang(), {}, 0).x; }, xs);
        run("ABS modified Huang", [&] { return solve(A, b, Method::ModifiedHuang).x; }, xs);
        run("textbook LU (ref)", [&] { return testing::ref::lu_solve(A, b); }, xs);
#ifdef HAVE_LAPACKE
        run("LAPACK dgesv", [&] {
            std::vector<double> a = A.data, x = b; std::vector<lapack_int> ip(n);
            LAPACKE_dgesv(LAPACK_ROW_MAJOR, n, 1, a.data(), n, ip.data(), x.data(), 1);
            return Vector(x);
        }, xs);
#endif
#ifdef HAVE_EIGEN
        run("Eigen PartialPivLU", [&] {
            Eigen::MatrixXd E = Eigen::Map<const Eigen::Matrix<double, -1, -1, Eigen::RowMajor>>(A.data.data(), n, n);
            Eigen::VectorXd bb = Eigen::Map<const Eigen::VectorXd>(b.data(), n);
            Eigen::VectorXd x = E.partialPivLu().solve(bb);
            return Vector(x.data(), x.data() + n);
        }, xs);
#endif
    }
    // ------------------------------------------------------------------ least squares
    const std::size_t m = 4 * n;
    for (double cond : {1e2, 1e8, 1e12}) {
        Matrix A = with_condition(m, n, cond, 7);
        Vector xs = testing::random_vector(n, 9), b = matvec(A, xs);   // consistent: x* is the LS solution
        std::printf("\nLEAST SQUARES %zux%zu full rank, cond = %.0e\n", m, n, cond);
        run("ABS implicit QR (reproj.)", [&] { return least_squares_abs(A, b, LsMethod::ImplicitQR, [] { Options o; o.reprojections = 1; return o; }()).x; }, xs);
        run("ABS MGS factorisation (A5)", [&] { return MgsFactorization(A).solve(b); }, xs);
        run("ABS MGS, auto_tol", [&] { return MgsFactorization(A, auto_tol).solve(b); }, xs);
        run("ABS extended system (A1)", [&] { return least_squares_extended_system(A, b).x; }, xs);
        run("ABS Stewart-Cholesky (A3)", [&] { return least_squares_abs(A, b, LsMethod::StewartCholesky).x; }, xs);
        run("Householder QR (ref)", [&] { return testing::ref::qr_least_squares(A, b); }, xs);
#ifdef HAVE_LAPACKE
        run("LAPACK dgels (QR)", [&] {
            std::vector<double> a = A.data, x(m); std::copy(b.begin(), b.end(), x.begin());
            LAPACKE_dgels(LAPACK_ROW_MAJOR, 'N', m, n, 1, a.data(), n, x.data(), 1);
            return Vector(x.begin(), x.begin() + n);
        }, xs);
#endif
#ifdef HAVE_EIGEN
        run("Eigen HouseholderQR", [&] {
            Eigen::MatrixXd E = Eigen::Map<const Eigen::Matrix<double, -1, -1, Eigen::RowMajor>>(A.data.data(), m, n);
            Eigen::VectorXd bb = Eigen::Map<const Eigen::VectorXd>(b.data(), m);
            Eigen::VectorXd x = E.householderQr().solve(bb);
            return Vector(x.data(), x.data() + n);
        }, xs);
#endif
    }
    // ------------------------------------------------------------------ rank deficient
    {
        const std::size_t r = n / 2;
        Matrix V;
        Matrix A = with_condition(m, n, 1e4, 11, r, &V);   // rank r, cond of the nonzero part 1e4
        Vector z = testing::random_vector(n, 13), b = matvec(A, z);
        // EXACT minimum-norm solution by construction: the projection of z onto the row space = V_r V_r^T z.
        Vector ref(n, 0.0);
        for (std::size_t k = 0; k < r; ++k) {
            double c = 0;
            for (std::size_t j = 0; j < n; ++j) c += V(j, k) * z[j];
            for (std::size_t j = 0; j < n; ++j) ref[j] += c * V(j, k);
        }
        std::printf("\nRANK DEFICIENT %zux%zu, true rank %zu (exact minimum-norm solution known)\n", m, n, r);
        run("ABS extended system (A1)", [&] { return least_squares_extended_system(A, b).x; }, ref);
        run("ABS A1, auto_tol", [&] { return least_squares_extended_system(A, b, auto_tol).x; }, ref);
        run("ABS MGS factorisation (A5)", [&] { return MgsFactorization(A).solve(b); }, ref);
        run("ABS MGS, auto_tol", [&] { return MgsFactorization(A, auto_tol).solve(b); }, ref);
        std::printf("  ABS ranks found: A1 %zu, A5 %zu\n", least_squares_extended_system(A, b).rank, MgsFactorization(A).rank);
#ifdef HAVE_LAPACKE
        run("LAPACK dgelsd (SVD)", [&] {
            std::vector<double> a = A.data, x(m); std::copy(b.begin(), b.end(), x.begin()); std::vector<double> sv(n); lapack_int rk;
            LAPACKE_dgelsd(LAPACK_ROW_MAJOR, m, n, 1, a.data(), n, x.data(), 1, sv.data(), 1e-10, &rk);
            std::printf("  dgelsd rank (rcond 1e-10) = %d\n", (int)rk);
            return Vector(x.begin(), x.begin() + n);
        }, ref);
#endif
    }
    return 0;
}

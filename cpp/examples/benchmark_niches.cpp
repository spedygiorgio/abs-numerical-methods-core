// benchmark_niches.cpp - the two situations where the ABS structure should pay off.
//
//  (A) STREAMING: equations arrive one at a time and after EACH arrival we want a solution that
//      satisfies all of them.  ABS: one O(n k) step per equation (IncrementalLx).  Baseline:
//      re-solve from scratch with Eigen's column-pivoted Householder QR (also a "basic" solution),
//      measured at several sizes k.
//  (B) KKT / equality-constrained QP: ABS null-space method (one pass gives particular solution,
//      null space and multipliers) versus the full KKT matrix by LU (Eigen, LAPACK dgesv) and the
//      classic QR null-space method.
// Both need Eigen; (B) also uses LAPACK when available.
#include <chrono>
#include <cstdio>

#include "absla/absla.hpp"
#include "../tests/testing.hpp"
#include <Eigen/Dense>
#ifdef HAVE_LAPACKE
#include <lapacke.h>
#endif
using namespace absla;
using Clock = std::chrono::steady_clock;
static double since(Clock::time_point t) { return std::chrono::duration<double>(Clock::now() - t).count(); }
using EM = Eigen::Matrix<double, -1, -1, Eigen::RowMajor>;

int main(int argc, char** argv) {
    // ------------------------------------------------------------------ (A) streaming
    {
        const std::size_t n = argc > 1 ? std::atoi(argv[1]) : 1000, m = 4 * n / 5;
        Matrix A = testing::random_matrix(m, n, 1);
        Vector b = testing::random_vector(m, 2);
        std::printf("(A) STREAMING: n=%zu unknowns, %zu equations arriving one by one\n", n, m);
        IncrementalLx s(n);
        auto t0 = Clock::now();
        double t_last = 0;
        for (std::size_t i = 0; i < m; ++i) {
            s.add_equation(A.row(i), b[i]);
            if ((i + 1) % (m / 4) == 0) {
                const double t = since(t0);
                // baseline: refactor the first k = i+1 rows from scratch
                const std::size_t k = i + 1;
                Eigen::MatrixXd E = Eigen::Map<const EM>(A.data.data(), k, n);
                Eigen::VectorXd bb = Eigen::Map<const Eigen::VectorXd>(b.data(), k);
                auto t1 = Clock::now();
                Eigen::VectorXd x = E.colPivHouseholderQr().solve(bb);
                const double tb = since(t1);
                std::printf("  k=%5zu  ABS per update (avg of last block) %.2e s (cumulative %.3f s) | Eigen ColPivQR re-solve %.3f s | residuals ABS %.1e, Eigen %.1e\n",
                            k, (t - t_last) / (m / 4), t, tb, std::sqrt([&] { double r = 0; for (std::size_t q = 0; q < k; ++q) { double v = dot(A.row(q), s.x().data(), n) - b[q]; r += v * v; } return r; }()),
                            (E * x - bb).norm());
            }
            if ((i + 1) % (m / 4) == 0) t_last = since(t0);
        }
    }
    // ------------------------------------------------------------------ (B) KKT
    for (std::size_t n : {200, 400, 800}) {
        const std::size_t k = n / 4;
        Matrix M = testing::random_matrix(n, n, 3);
        Matrix G = testing::spd_matrix(n, 4);
        Matrix C = testing::random_matrix(k, n, 5);
        Vector g = testing::random_vector(n, 6), c = testing::random_vector(k, 7);
        std::printf("\n(B) KKT n=%zu, k=%zu constraints (max-norm KKT residual)\n", n, k);
        auto report = [&](const char* name, double t, const Vector& p, const Vector& lam) {
            std::printf("  %-28s %8.3f s   residual %.2e\n", name, t, detail::kkt_residual(G, g, C, c, p, lam));
        };
        { auto t = Clock::now(); KktResult r = solve_kkt_null_space(G, g, C, c); report("ABS null-space (compact LX)", since(t), r.p, r.lambda); }
        { auto t = Clock::now(); KktResult r = solve_kkt_full(G, g, C, c); report("ABS full KKT (LX)", since(t), r.p, r.lambda); }
        {   // full KKT by Eigen LU
            auto t = Clock::now();
            Eigen::MatrixXd K = Eigen::MatrixXd::Zero(n + k, n + k);
            for (std::size_t i = 0; i < n; ++i) for (std::size_t j = 0; j < n; ++j) K(i, j) = G(i, j);
            for (std::size_t j = 0; j < k; ++j) for (std::size_t i = 0; i < n; ++i) K(n + j, i) = K(i, n + j) = C(j, i);
            Eigen::VectorXd rhs(n + k);
            for (std::size_t i = 0; i < n; ++i) rhs[i] = g[i];
            for (std::size_t j = 0; j < k; ++j) rhs[n + j] = c[j];
            Eigen::VectorXd x = K.partialPivLu().solve(rhs);
            Vector p(x.data(), x.data() + n), lam(x.data() + n, x.data() + n + k);
            report("Eigen LU on full KKT", since(t), p, lam);
        }
        {   // classic null-space method with a Householder QR of C^T
            auto t = Clock::now();
            Eigen::MatrixXd Ct(n, k);
            for (std::size_t i = 0; i < n; ++i) for (std::size_t j = 0; j < k; ++j) Ct(i, j) = C(j, i);
            Eigen::HouseholderQR<Eigen::MatrixXd> qr(Ct);
            Eigen::MatrixXd Q = qr.householderQ() * Eigen::MatrixXd::Identity(n, n);
            Eigen::MatrixXd Y = Q.leftCols(k), Z = Q.rightCols(n - k);
            Eigen::MatrixXd R = qr.matrixQR().topLeftCorner(k, k).triangularView<Eigen::Upper>();
            Eigen::VectorXd cc = Eigen::Map<const Eigen::VectorXd>(c.data(), k);
            Eigen::VectorXd py = R.transpose().triangularView<Eigen::Lower>().solve(cc);   // C Y py = c, C Y = R^T
            Eigen::MatrixXd Ge(n, n);
            for (std::size_t i = 0; i < n; ++i) for (std::size_t j = 0; j < n; ++j) Ge(i, j) = G(i, j);
            Eigen::VectorXd ge = Eigen::Map<const Eigen::VectorXd>(g.data(), n);
            Eigen::VectorXd p0 = Y * py;
            Eigen::VectorXd q = (Z.transpose() * Ge * Z).ldlt().solve(Z.transpose() * (ge - Ge * p0));
            Eigen::VectorXd p = p0 + Z * q;
            Eigen::VectorXd lam = R.triangularView<Eigen::Upper>().solve(Y.transpose() * (ge - Ge * p));
            report("Eigen QR null-space", since(t), Vector(p.data(), p.data() + n), Vector(lam.data(), lam.data() + k));
        }
    }
    return 0;
}

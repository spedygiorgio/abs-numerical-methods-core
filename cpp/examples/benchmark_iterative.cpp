// benchmark_iterative.cpp - Plan part A: ABS forms of CG / GMRES / LSQR against the classical
// Krylov solvers (docs/PLAN_COMPARISONS_SPARSE_LIMITED_MEMORY.md, A1-A5).
//
// Four experiments (all from x_0 = 0, known solution x*, b = A x*):
//
//   I1  SPD, Strakos spectrum, increasing condition number.  The classic test where CG LOSES
//       ORTHOGONALITY (Strakos 1991, Greenbaum-Strakos 1992): eigenvalues
//           lambda_i = l_1 + (i-1)/(n-1) (l_n - l_1) rho^(n-i)
//       crowd at the lower end, with a few large outliers.  The matrix is applied implicitly
//       as A = Q diag(lambda) Q^T, Q a Householder reflection (dense in effect, O(n) per product).
//       Measured: iterations to ||r|| <= 1e-8 ||b||, A-norm error, and the loss of orthogonality
//       of the residuals  max_{i<j} |r_i^T r_j| / (||r_i|| ||r_j||)  (0 in exact arithmetic).
//   I2  SPD, 2D Poisson (sparse, CSR), growing size: the price of the Abaffian when it is NOT
//       needed (CG converges fine).
//   I3  Nonsymmetric, 2D convection-diffusion, increasing Peclet number: GMRES, GMRES(30) vs
//       ABS-GMRES full / restarted / truncated (and Eigen BiCGSTAB when Eigen is available).
//   I4  Sparse least squares 3000 x 1000 with geometric column scaling (condition up to ~1e8):
//       LSQR vs ABS-LSQR, error against a dense QR solution (Eigen) when available.
//
// Build: part of cpp/CMakeLists.txt (benchmark_iterative).  Run: ./benchmark_iterative
#include <cstdio>
#include <random>

#include "absla/krylov.hpp"
#ifdef HAVE_EIGEN
#include <Eigen/Dense>
#include <Eigen/Sparse>
#endif

using namespace absla;

// ---------------------------------------------------------------------------------------------
// Strakos operator  A = Q diag(lambda) Q^T,  Q = I - 2 w w^T  (w unit vector).
// It satisfies the operator concept of krylov.hpp: rows, cols, matvec, matTvec.
// ---------------------------------------------------------------------------------------------
struct StrakosOperator {
    std::size_t rows, cols;
    Vector lambda, w;
    StrakosOperator(std::size_t n, double cond, double rho, unsigned seed) : rows(n), cols(n), lambda(n), w(n) {
        const double l1 = 1.0 / cond, ln = 1.0;
        for (std::size_t i = 0; i < n; ++i)
            lambda[i] = l1 + double(i) / double(n - 1) * (ln - l1) * std::pow(rho, double(n - 1 - i));
        std::mt19937 g(seed);
        std::normal_distribution<double> N;
        for (double& t : w) t = N(g);
        const double nw = norm(w);
        for (double& t : w) t /= nw;
    }
    Vector reflect(const Vector& x) const {        // Q x = x - 2 w (w^T x)
        Vector y = x;
        const double c = 2.0 * dot(w, x);
        for (std::size_t k = 0; k < y.size(); ++k) y[k] -= c * w[k];
        return y;
    }
};
Vector matvec(const StrakosOperator& A, const Vector& x) {
    Vector y = A.reflect(x);
    for (std::size_t k = 0; k < y.size(); ++k) y[k] *= A.lambda[k];
    return A.reflect(y);
}
Vector matTvec(const StrakosOperator& A, const Vector& x) { return matvec(A, x); }   // symmetric

// ---------------------------------------------------------------------------------------------
template <class Op>
static double true_relres(const Op& A, const Vector& x, const Vector& b) {
    Vector r = matvec(A, x);
    for (std::size_t i = 0; i < r.size(); ++i) r[i] -= b[i];
    return norm(r) / norm(b);
}
template <class Op>
static double a_norm_error(const Op& A, const Vector& x, const Vector& xs) {   // ||x - x*||_A / ||x*||_A
    Vector e(x.size());
    for (std::size_t k = 0; k < e.size(); ++k) e[k] = x[k] - xs[k];
    return std::sqrt(dot(e, matvec(A, e)) / dot(xs, matvec(A, xs)));
}
static double rel_error(const Vector& x, const Vector& xs) {
    double s = 0, t = 0;
    for (std::size_t k = 0; k < x.size(); ++k) s += (x[k] - xs[k]) * (x[k] - xs[k]), t += xs[k] * xs[k];
    return std::sqrt(s / t);
}
static Vector random_vec(std::size_t n, unsigned seed) {
    std::mt19937 g(seed);
    std::uniform_real_distribution<double> U(-1, 1);
    Vector v(n);
    for (double& t : v) t = U(g);
    return v;
}
// Observer that stores the normalised residuals, then reports their loss of orthogonality.
struct OrthogonalityProbe {
    std::vector<Vector> R;
    std::size_t limit;
    explicit OrthogonalityProbe(std::size_t lim) : limit(lim) {}
    std::function<void(std::size_t, const Vector&, const Vector&)> observer() {
        return [this](std::size_t, const Vector&, const Vector& r) {
            if (R.size() >= limit) return;
            Vector q = r;
            const double nr = norm(q);
            for (double& t : q) t /= nr;
            R.push_back(std::move(q));
        };
    }
    double loss() const {
        double worst = 0;
        for (std::size_t i = 0; i < R.size(); ++i)
            for (std::size_t j = i + 1; j < R.size(); ++j) worst = std::max(worst, std::fabs(dot(R[i], R[j])));
        return worst;
    }
};
static void line(const IterativeResult& R, double relres, double err, const char* errname) {
    std::printf("  %-26s its %6zu  A-products %6zu  mem %8.2f MB  time %8.4f s  relres %.1e  %s %.1e%s\n",
                R.method.c_str(), R.iterations, R.matvecs, R.memory_doubles * 8.0 / 1e6, R.seconds, relres,
                errname, err, R.converged ? "" : "  (NOT converged)");
}

int main() {
    // ------------------------------------------------------------------------------------------
    std::printf("== I1. SPD Strakos spectrum, n = 1000, rho = 0.95: loss of orthogonality in CG ==\n");
    for (double cond : {1e2, 1e4, 1e6, 1e8, 1e10}) {
        const std::size_t n = 1000;
        const StrakosOperator A(n, cond, 0.95, 1);
        const Vector xs = random_vec(n, 2), b = matvec(A, xs);
        std::printf(" cond %.0e\n", cond);
        IterativeOptions o;
        o.tol = 1e-8;
        o.max_iter = 6 * n;
        struct Run { const char* label; std::size_t window; int kind; };   // kind 0 = CG, 1 = ABS-CG, 2 = CG reorth
        for (Run run : {Run{"CG", 0, 0}, Run{"CG + reorth", 0, 2}, Run{"ABS-CG full", 0, 1}, Run{"ABS-CG window 1", 1, 1}, Run{"ABS-CG window 20", 20, 1}}) {
            OrthogonalityProbe probe(n);
            IterativeOptions oo = o;
            oo.window = run.window;
            oo.reorthogonalize = run.kind == 2;
            oo.observer = probe.observer();
            const IterativeResult R = run.kind == 1 ? abs_cg(A, b, oo) : cg(A, b, oo);
            line(R, true_relres(A, R.x, b), a_norm_error(A, R.x, xs), "A-err");
            std::printf("  %-26s loss of orthogonality of the residuals: %.1e\n", "", probe.loss());
        }
    }

    // ------------------------------------------------------------------------------------------
    std::printf("\n== I2. SPD 2D Poisson (CSR): the price of the Abaffian when CG needs no help ==\n");
    for (std::size_t k : {50, 100, 150}) {
        const SparseMatrix A = problems::poisson2d(k);
        const Vector xs = random_vec(A.rows, 3), b = matvec(A, xs);
        std::printf(" n = %zu (grid %zu x %zu), nnz = %zu\n", A.rows, k, k, A.nnz());
        IterativeOptions o;
        o.tol = 1e-8;
        for (std::size_t window : {std::size_t(0), std::size_t(1), std::size_t(10)}) {
            IterativeOptions oo = o;
            oo.window = window;
            const IterativeResult R = abs_cg(A, b, oo);
            line(R, true_relres(A, R.x, b), a_norm_error(A, R.x, xs), "A-err");
        }
        const IterativeResult C = cg(A, b, o);
        line(C, true_relres(A, C.x, b), a_norm_error(A, C.x, xs), "A-err");
        IterativeOptions ro = o;
        ro.reorthogonalize = true;
        const IterativeResult CR = cg(A, b, ro);
        line(CR, true_relres(A, CR.x, b), a_norm_error(A, CR.x, xs), "A-err");
#ifdef HAVE_EIGEN
        {   // Eigen's CG (Jacobi preconditioner = identity here since the diagonal is constant)
            std::vector<Eigen::Triplet<double>> t;
            for (std::size_t i = 0; i < A.rows; ++i)
                for (std::size_t q = A.row_ptr[i]; q < A.row_ptr[i + 1]; ++q) t.emplace_back(int(i), int(A.col[q]), A.val[q]);
            Eigen::SparseMatrix<double> E(int(A.rows), int(A.cols));
            E.setFromTriplets(t.begin(), t.end());
            Eigen::VectorXd eb = Eigen::Map<const Eigen::VectorXd>(b.data(), long(b.size()));
            const auto t0 = std::chrono::steady_clock::now();
            Eigen::ConjugateGradient<Eigen::SparseMatrix<double>, Eigen::Lower | Eigen::Upper> solver(E);
            solver.setTolerance(1e-8);
            Eigen::VectorXd ex = solver.solve(eb);
            const double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            Vector x(ex.data(), ex.data() + ex.size());
            std::printf("  %-26s its %6ld  %37s time %8.4f s  relres %.1e  A-err %.1e\n", "Eigen ConjugateGradient",
                        long(solver.iterations()), "", sec, true_relres(A, x, b), a_norm_error(A, x, xs));
        }
#endif
    }

    // ------------------------------------------------------------------------------------------
    std::printf("\n== I3. Nonsymmetric 2D convection-diffusion, n = 4096 (64 x 64 grid) ==\n");
    for (double pe : {0.1, 0.5, 1.0, 2.0}) {
        const SparseMatrix A = problems::convection_diffusion2d(64, pe);
        const Vector xs = random_vec(A.rows, 4), b = matvec(A, xs);
        std::printf(" Peclet %.1f\n", pe);
        IterativeOptions o;
        o.tol = 1e-8;
        o.max_iter = 20000;
        IterativeOptions r30 = o, w30 = o;
        r30.restart = 30;
        w30.window = 30;
        for (const IterativeResult& R : {gmres(A, b, o), abs_gmres(A, b, o), gmres(A, b, r30), abs_gmres(A, b, r30), abs_gmres(A, b, w30)})
            line(R, true_relres(A, R.x, b), rel_error(R.x, xs), "err");
#ifdef HAVE_EIGEN
        {
            std::vector<Eigen::Triplet<double>> t;
            for (std::size_t i = 0; i < A.rows; ++i)
                for (std::size_t q = A.row_ptr[i]; q < A.row_ptr[i + 1]; ++q) t.emplace_back(int(i), int(A.col[q]), A.val[q]);
            Eigen::SparseMatrix<double, Eigen::RowMajor> E(int(A.rows), int(A.cols));
            E.setFromTriplets(t.begin(), t.end());
            Eigen::VectorXd eb = Eigen::Map<const Eigen::VectorXd>(b.data(), long(b.size()));
            const auto t0 = std::chrono::steady_clock::now();
            Eigen::BiCGSTAB<Eigen::SparseMatrix<double, Eigen::RowMajor>, Eigen::IdentityPreconditioner> solver(E);
            solver.setTolerance(1e-8);
            solver.setMaxIterations(20000);
            Eigen::VectorXd ex = solver.solve(eb);
            const double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            Vector x(ex.data(), ex.data() + ex.size());
            std::printf("  %-26s its %6ld  A-products %6ld  %20s time %8.4f s  relres %.1e  err %.1e\n", "Eigen BiCGSTAB",
                        long(solver.iterations()), 2 * long(solver.iterations()), "", sec, true_relres(A, x, b), rel_error(x, xs));
        }
#endif
    }

    // ------------------------------------------------------------------------------------------
    std::printf("\n== I4. Sparse least squares 3000 x 1000, 8 non-zeros per row, geometric column scaling ==\n");
    for (double cond : {1e2, 1e4, 1e6, 1e8}) {
        const std::size_t m = 3000, n = 1000;
        SparseMatrix A = problems::random_sparse(m, n, 8, 5);
        Vector sc(n);
        for (std::size_t j = 0; j < n; ++j) sc[j] = std::pow(cond, -double(j) / double(n - 1));
        problems::scale_columns(A, sc);
        const Vector xs = random_vec(n, 6);
        Vector b = matvec(A, xs);
        const Vector noise = random_vec(m, 7);               // incompatible right-hand side
        for (std::size_t i = 0; i < m; ++i) b[i] += 1e-3 * noise[i];
        std::printf(" column scaling 1 .. %.0e\n", 1.0 / cond);
        Vector xls;
        double rls = 0.0;                                     // ||b - A x_LS|| (dense QR)
#ifdef HAVE_EIGEN
        {
            Eigen::MatrixXd D = Eigen::MatrixXd::Zero(long(m), long(n));
            for (std::size_t i = 0; i < m; ++i)
                for (std::size_t q = A.row_ptr[i]; q < A.row_ptr[i + 1]; ++q) D(long(i), long(A.col[q])) = A.val[q];
            Eigen::VectorXd eb = Eigen::Map<const Eigen::VectorXd>(b.data(), long(m));
            const auto t0 = std::chrono::steady_clock::now();
            Eigen::VectorXd ex = D.householderQr().solve(eb);
            const double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            xls.assign(ex.data(), ex.data() + n);
            rls = (D * ex - eb).norm();
            Eigen::BDCSVD<Eigen::MatrixXd> svd(D);
            std::printf("  dense Householder QR (Eigen): %.3f s, cond(A) = %.1e\n", sec,
                        svd.singularValues()(0) / svd.singularValues()(long(n) - 1));
        }
#endif
        IterativeOptions o;
        o.tol = 1e-10;
        o.max_iter = 10 * n;
        for (const IterativeResult& R : {lsqr(A, b, o), abs_lsqr(A, b, o)}) {
            Vector r = matvec(A, R.x);
            for (std::size_t i = 0; i < m; ++i) r[i] -= b[i];
            const double nrm = norm(matTvec(A, r)) / norm(matTvec(A, b));
            line(R, nrm, xls.empty() ? 0.0 : rel_error(R.x, xls), "err vs QR");
            if (rls > 0) std::printf("  %-26s ||A^T r||/||A^T b|| %.1e   excess residual (||r|| - ||r_QR||)/||r_QR|| = %.1e\n", "",
                                     nrm, (norm(r) - rls) / rls);
        }
    }
    return 0;
}

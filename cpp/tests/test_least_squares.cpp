// test_least_squares.cpp - Phase 3a: the least-squares algorithms of Spedicato-Bodon (MP93).
// Every algorithm is compared with an independent Householder-QR solution (ref::qr_least_squares)
// or, for rank-deficient problems, with the defining properties of the minimum-norm solution.
#include <array>

#include "testing.hpp"
using namespace absla;
using namespace testing;

// The residual VECTOR A x - b.
static Vector residual_vec(const Matrix& A, const Vector& x, const Vector& b) {
    Vector r = matvec(A, x);
    for (std::size_t i = 0; i < r.size(); ++i) r[i] -= b[i];
    return r;
}

int main() {
    // ---- full column rank, overdetermined ------------------------------------------------------
    {
        Matrix A = random_matrix(25, 7, 1);
        Vector b = random_vector(25, 2);
        Vector xref = ref::qr_least_squares(A, b);
        check(max_abs_diff(least_squares_extended_system(A, b).x, xref) < 1e-9, "Alg 1 (extended system) matches Householder QR");
        check(max_abs_diff(least_squares_abs(A, b, LsMethod::StewartHuang).x, xref) < 1e-8, "Alg 2 (Stewart-Huang) matches QR");
        check(max_abs_diff(least_squares_abs(A, b, LsMethod::StewartCholesky).x, xref) < 1e-8, "Alg 3 (Stewart-Cholesky) matches QR");
        check(max_abs_diff(least_squares_abs(A, b, LsMethod::ImplicitQR).x, xref) < 1e-9, "Alg 4 (implicit QR) matches QR");
        MgsFactorization F(A);
        check(F.rank == 7, "Alg 5 finds rank 7");
        check(max_abs_diff(F.solve(b), xref) < 1e-9, "Alg 5 (MGS factorisation) matches QR");
        // Alg 6: factors from ONE implicit-QR run reused for several right-hand sides
        Options opt; opt.reprojections = 1;
        GenericResult g = solve_generic(A, b, params::implicit_qr(), opt, {}, 7);
        double worst = 0;
        for (unsigned s = 10; s < 14; ++s) {
            Vector b2 = random_vector(25, s);
            worst = std::max(worst, max_abs_diff(least_squares_from_qr_factors(g, b2), ref::qr_least_squares(A, b2)));
        }
        check(worst < 1e-9, "Alg 6 (factors reused for 4 right-hand sides) matches QR (" + num(worst) + ")");
    }
    // ---- Alg 6 on an ill-conditioned matrix: the scaling vectors are no longer orthogonal --------
    // A = U diag(sigma) W^T, sigma from 1 to 1e-12; the old formula sum p_i (v_i.b)/(v_i.v_i) gave
    // a relative error of about 1e7 here.
    {
        const std::size_t m = 240, n = 60;
        Matrix U = MgsFactorization(random_matrix(m, n, 11)).Q, W = MgsFactorization(random_matrix(n, n, 12)).Q;
        Matrix A(m, n, 0.0);
        for (std::size_t k = 0; k < n; ++k) {
            const double s = std::pow(1e12, -(double)k / (n - 1));
            for (std::size_t i = 0; i < m; ++i)
                for (std::size_t j = 0; j < n; ++j) A(i, j) += U(i, k) * s * W(j, k);
        }
        auto rel = [](const Vector& x, const Vector& y) {
            double a = 0, c = 0;
            for (std::size_t i = 0; i < y.size(); ++i) a += (x[i] - y[i]) * (x[i] - y[i]), c += y[i] * y[i];
            return std::sqrt(a / c);
        };
        Vector xs = random_vector(n, 13);
        Vector b2 = matvec(A, xs);
        GenericResult g = solve_generic(A, random_vector(m, 14), params::implicit_qr(), Options{}, {}, n);
        const double e_generic = rel(least_squares_from_qr_factors(g, b2), xs);
        ImplicitQrOptions o;
        o.reproject_scaling = true;
        const double e_compact = rel(least_squares_from_qr_factors(implicit_qr_least_squares(A, random_vector(m, 14), o), b2), xs);
        const double e_hh = rel(ref::qr_least_squares(A, b2), xs);
        check(e_generic < 1e-3, "Alg 6, cond 1e12, generic factors: error " + num(e_generic) + " (Householder " + num(e_hh) + ")");
        check(e_compact < 1e-3, "Alg 6, cond 1e12, compact factors with reprojection: error " + num(e_compact));
    }
    // ---- rank deficient: minimum-norm solution -------------------------------------------------
    {
        Matrix A = random_matrix(15, 6, 5);
        for (std::size_t i = 0; i < 15; ++i) A(i, 3) = A(i, 0) + A(i, 1);   // column 3 = column 0 + column 1
        Vector n0 = {1, 1, 0, -1, 0, 0};                                      // spans Null(A)
        Vector b = random_vector(15, 6);
        LeastSquaresResult r1 = least_squares_extended_system(A, b);
        MgsFactorization F(A);
        Vector x5 = F.solve(b);
        check(r1.rank == 5 && F.rank == 5, "both algorithms find rank 5");
        check(max_abs_diff(r1.x, x5) < 1e-8, "Alg 1 and Alg 5 agree on the minimum-norm solution");
        Vector grad = matTvec(A, residual_vec(A, r1.x, b));
        check(norm(grad) < 1e-9, "normal equations A^T(Ax-b)=0 hold");
        check(std::fabs(dot(r1.x, n0)) < 1e-9, "x is orthogonal to the null space (minimum norm)");
        // adaptive tolerance (absla::auto_tol) must reach the same rank decisions
        check(MgsFactorization(A, auto_tol).rank == 5, "auto_tol: MGS still finds rank 5");
        ImplicitOptions io; io.dep_tol = auto_tol;
        Vector bc = matvec(A, random_vector(6, 77));             // a compatible right-hand side
        check(solve_implicit(A, bc, io).rank == 5, "auto_tol: implicit LX still finds rank 5");
        // pseudoinverse: the four Moore-Penrose conditions
        Matrix X = F.pseudoinverse();
        Matrix AXA = matmul(matmul(A, X), A), XAX = matmul(matmul(X, A), X);
        double e1 = 0, e2 = 0;
        for (std::size_t k = 0; k < A.data.size(); ++k) e1 = std::max(e1, std::fabs(AXA.data[k] - A.data[k]));
        for (std::size_t k = 0; k < X.data.size(); ++k) e2 = std::max(e2, std::fabs(XAX.data[k] - X.data[k]));
        check(e1 < 1e-9 && e2 < 1e-9, "pseudoinverse satisfies A X A = A and X A X = X");
    }
    // ---- underdetermined consistent: x = A^T (A A^T)^-1 b ---------------------------------------
    {
        Matrix A = random_matrix(4, 10, 8);
        Vector b = random_vector(4, 9);
        Vector y = ref::lu_solve(matmul(A, transpose(A)), b);
        Vector xmin = matTvec(A, y);
        check(max_abs_diff(least_squares_extended_system(A, b).x, xmin) < 1e-9, "Alg 1 on an underdetermined system gives A^T (A A^T)^-1 b");
        check(max_abs_diff(MgsFactorization(A).solve(b), xmin) < 1e-9, "Alg 5 on an underdetermined system gives the same");
    }
    // ---- the general functions: any shape and rank, up to cond 1e10 --------------------------------
    // Data known by construction: A = U_r diag(sigma) W_r^T, b = A z, minimum-norm solution W_r W_r^T z.
    for (auto [m, n, r] : {std::array<std::size_t, 3>{40, 15, 15}, {40, 15, 9}, {40, 36, 36}, {40, 36, 30}, {15, 40, 15}, {15, 40, 9}}) {
        const std::size_t k = std::min(m, n);
        const Matrix U = MgsFactorization(random_matrix(m, k, 41)).Q, W = MgsFactorization(random_matrix(n, k, 42)).Q;
        for (double cond : {1e2, 1e10}) {
            Matrix A(m, n);
            const Vector z = random_vector(n, 43);
            Vector xs(n, 0.0);
            for (std::size_t t = 0; t < r; ++t) {
                const double s = std::pow(cond, -(double)t / (r - 1));
                double c = 0;
                for (std::size_t j = 0; j < n; ++j) c += W(j, t) * z[j];
                for (std::size_t j = 0; j < n; ++j) xs[j] += c * W(j, t);
                for (std::size_t i = 0; i < m; ++i)
                    for (std::size_t j = 0; j < n; ++j) A(i, j) += U(i, t) * s * W(j, t);
            }
            const Vector b = matvec(A, z);
            const auto error = [&](const Vector& x) { return max_abs_diff(x, xs) / norm(xs); };
            const double bound = 1e-14 * cond;       // about 50 eps cond(A): no cond(A)^2
            const std::string what = std::to_string(m) + "x" + std::to_string(n) + " rank " + std::to_string(r) + ", cond " + num(cond) + ", ";
            const LeastSquaresResult a = least_squares_min_norm(A, b, 1e-12);
            check(a.rank == r && error(a.x) < bound, what + "least_squares_min_norm: error " + num(error(a.x)));
            const ImplicitLxLeastSquaresResult e = implicit_lx_least_squares(A, b, 1e-12);
            check(e.rank == r && e.dependent_rows.size() == m - r && error(e.x) < bound, what + "implicit_lx_least_squares: error " + num(error(e.x)));
            check(e.growth <= 2.1 * std::sqrt((double)(m - r) * r), what + "multipliers of the dependent rows bounded (" + num(e.growth) + ")");
            for (bool gs : {false, true}) {
                ImplicitQrOptions o;
                o.min_norm = o.reproject_scaling = true;
                o.gram_schmidt = gs;
                const ImplicitQrResult q = implicit_qr_least_squares(A, b, o);
                check(q.rank == r && q.null_vectors.size() == n - r && error(q.x) < bound,
                      what + (gs ? "implicit QR, Gram-Schmidt form: error " : "implicit QR, min_norm: error ") + num(error(q.x)));
            }
        }
    }
    // A right-hand side out of the range, deficient rank: normal equations and orthogonality to Null(A).
    {
        Matrix A = random_matrix(20, 8, 51);
        for (std::size_t i = 0; i < 20; ++i) A(i, 6) = A(i, 2) - 2 * A(i, 4);
        const Vector b = random_vector(20, 52), x = least_squares_min_norm(A, b).x;
        const Vector y = implicit_lx_least_squares(A, b).x;
        check(norm(matTvec(A, residual_vec(A, x, b))) < 1e-13 && std::fabs(x[2] - 2 * x[4] - x[6]) < 1e-13, "least_squares_min_norm: A^T r = 0, minimum norm");
        check(max_abs_diff(x, y) < 1e-12, "implicit_lx_least_squares: the same solution");
    }
    // Entries of the order of 1e200: the squares overflow.
    {
        Matrix A = random_matrix(12, 5, 53);
        const Vector z = random_vector(5, 54), b = matvec(A, z);
        for (double& t : A.data) t *= 1e200;
        Vector x = least_squares_min_norm(A, b).x;
        for (double& t : x) t *= 1e200;
        check(max_abs_diff(x, z) < 1e-13, "least_squares_min_norm with entries of the order of 1e200");
    }
    return finish();
}

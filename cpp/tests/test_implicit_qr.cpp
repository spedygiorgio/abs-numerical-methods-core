// test_implicit_qr.cpp - compact implicit QR (implicit_qr.hpp) with and without reprojection.
//
// Checked: (1) without reprojection the compact code reproduces the general engine
// solve_generic(params::implicit_qr()) step for step; (2) all four variants give the least-squares
// solution of a full-rank overdetermined system (compared with Householder QR) and the exact
// solution of a square system; (3) the defining ABS properties (P unit upper triangular, V^T V
// diagonal, A^T r = 0); (4) reprojection of the scaling vectors restores their orthogonality on an
// ill-conditioned matrix and, with it, the reuse of the factors for a new right-hand side; (5) a dependent column is detected and skipped.
#include "absla/implicit_qr.hpp"
#include "testing.hpp"
using namespace absla;
using namespace testing;

// A = U diag(sigma) W^T with sigma geometric from 1 to 1/cond (U, W from Gram-Schmidt).
static Matrix with_condition(std::size_t m, std::size_t n, double cond, unsigned seed) {
    Matrix U = MgsFactorization(random_matrix(m, m, seed)).Q, W = MgsFactorization(random_matrix(n, n, seed + 1)).Q;
    Matrix A(m, n, 0.0);
    for (std::size_t k = 0; k < n; ++k) {
        const double s = std::pow(cond, -(double)k / (n - 1));
        for (std::size_t i = 0; i < m; ++i)
            for (std::size_t j = 0; j < n; ++j) A(i, j) += U(i, k) * s * W(j, k);
    }
    return A;
}
static double rel_err(const Vector& x, const Vector& y) {
    double a = 0, b = 0;
    for (std::size_t i = 0; i < y.size(); ++i) a += (x[i] - y[i]) * (x[i] - y[i]), b += y[i] * y[i];
    return std::sqrt(a / b);
}
static double normal_eq_residual(const Matrix& A, const Vector& x, const Vector& b) {
    Vector r = matvec(A, x);
    for (std::size_t i = 0; i < r.size(); ++i) r[i] -= b[i];
    return norm(matTvec(A, r)) / norm(b);
}
static ImplicitQrOptions variant(int f) {
    ImplicitQrOptions o;
    o.reproject_search = f & 1;
    o.reproject_scaling = f & 2;
    return o;
}
static const char* vname[4] = {"no reprojection", "search reprojected", "scaling reprojected", "both reprojected"};

int main() {
    // ---- (1) same iterates as the general engine -------------------------------------------------
    {
        Matrix A = random_matrix(30, 12, 1);
        Vector b = random_vector(30, 2);
        ImplicitQrResult R = implicit_qr_least_squares(A, b);
        GenericResult g = solve_generic(A, b, params::implicit_qr(), Options{}, {}, 12);
        double dp = 0;
        for (std::size_t t = 0; t < 12; ++t) dp = std::max(dp, max_abs_diff(R.P[t], g.P[t]));
        check(R.rank == 12 && max_abs_diff(R.x, g.x) < 1e-12, "compact implicit QR = solve_generic(implicit_qr) on x");
        check(dp < 1e-12, "compact implicit QR = solve_generic(implicit_qr) on every search vector (" + num(dp) + ")");
    }
    // ---- (2)+(3) least squares, all variants -----------------------------------------------------
    {
        Matrix A = random_matrix(40, 15, 3);
        Vector b = random_vector(40, 4);
        Vector xref = ref::qr_least_squares(A, b);
        for (int f = 0; f < 4; ++f) {
            ImplicitQrResult R = implicit_qr_least_squares(A, b, variant(f));
            check(max_abs_diff(R.x, xref) < 1e-11, std::string(vname[f]) + ": least squares matches Householder QR");
            check(normal_eq_residual(A, R.x, b) < 1e-13, std::string(vname[f]) + ": A^T (A x - b) = 0");
            bool unit_upper = true;
            for (std::size_t t = 0; t < R.rank; ++t) {
                if (R.P[t][R.columns[t]] != 1.0) unit_upper = false;
                for (std::size_t j = R.columns[t] + 1; j < 15; ++j)
                    if (R.P[t][j] != 0.0) unit_upper = false;
            }
            check(unit_upper, std::string(vname[f]) + ": P is unit upper triangular");
            check(R.orthogonality_loss() < 1e-13, std::string(vname[f]) + ": scaling vectors orthogonal (" + num(R.orthogonality_loss()) + ")");
            check(max_abs_diff(R.solve(b), xref) < 1e-11, std::string(vname[f]) + ": solve(b) with the stored factors gives the same x");
        }
        Matrix S = well_conditioned(20, 5);
        Vector xs = random_vector(20, 6);
        Vector bs = matvec(S, xs);
        for (int f : {0, 3})
            check(max_abs_diff(implicit_qr_least_squares(S, bs, variant(f)).x, xs) < 1e-12,
                  std::string(vname[f]) + ": square system solved exactly");
    }
    // ---- (4) ill-conditioned: reprojection of the scaling vectors restores orthogonality ---------
    {
        Matrix A = with_condition(200, 50, 1e12, 7);
        Vector xs = random_vector(50, 8);
        Vector b = matvec(A, xs);
        double loss[4], err[4];
        for (int f = 0; f < 4; ++f) {
            ImplicitQrResult R = implicit_qr_least_squares(A, b, variant(f));
            loss[f] = R.orthogonality_loss();
            err[f] = rel_err(R.x, xs);
        }
        check(loss[0] > 1e-8, "cond 1e12, no reprojection: orthogonality is lost (" + num(loss[0]) + ")");
        check(loss[2] < 1e-14 && loss[3] < 1e-14, "cond 1e12, scaling reprojected: orthogonal to rounding (" + num(loss[3]) + ")");
        double worst = 0;
        for (int f = 0; f < 4; ++f) worst = std::max(worst, err[f]);
        // forward error is governed by cond * eps ~ 1e-4 for every variant (see the benchmark)
        check(worst < 1e-3, "cond 1e12: every variant has forward error within cond*eps (" + num(worst) + ")");
        check(normal_eq_residual(A, implicit_qr_least_squares(A, b, variant(3)).x, b) < 1e-13,
              "cond 1e12, both reprojected: A^T r = 0 to rounding");
        // factors reused for a new right-hand side (Algorithm 6): needs orthogonal v_t
        Vector xs2 = random_vector(50, 9);
        Vector b2 = matvec(A, xs2);
        const double e0 = rel_err(implicit_qr_least_squares(A, b, variant(0)).solve(b2), xs2);
        const double e3 = rel_err(implicit_qr_least_squares(A, b, variant(3)).solve(b2), xs2);
        check(e0 > 1e-1, "cond 1e12, factors WITHOUT reprojection: new right-hand side fails (" + num(e0) + ")");
        check(e3 < 1e-3, "cond 1e12, factors WITH reprojection: new right-hand side accurate (" + num(e3) + ")");
    }
    // ---- (5) dependent column ---------------------------------------------------------------------
    {
        Matrix A = random_matrix(30, 8, 9);
        for (std::size_t i = 0; i < 30; ++i) A(i, 5) = A(i, 1) - 2 * A(i, 2);
        Vector b = random_vector(30, 10);
        for (int f : {0, 3}) {
            ImplicitQrResult R = implicit_qr_least_squares(A, b, variant(f));
            check(R.rank == 7 && R.dependent_columns.size() == 1 && R.dependent_columns[0] == 5,
                  std::string(vname[f]) + ": column 5 detected as dependent");
            check(R.x[5] == 0.0 && normal_eq_residual(A, R.x, b) < 1e-13,
                  std::string(vname[f]) + ": basic least-squares solution (x_5 = 0, A^T r = 0)");
        }
    }
    // ---- (6) the Gram-Schmidt form (Bodon 1989): same vectors, smaller error at high condition numbers --
    {
        const Matrix A = random_matrix(30, 12, 61);
        const Vector b = random_vector(30, 62);
        ImplicitQrOptions o;
        o.gram_schmidt = true;
        const ImplicitQrResult g = implicit_qr_least_squares(A, b, o), a = implicit_qr_least_squares(A, b);
        double d = 0;
        for (std::size_t t = 0; t < 12; ++t) d = std::max({d, max_abs_diff(g.P[t], a.P[t]), max_abs_diff(g.V[t], a.V[t])});
        check(d < 1e-12 && max_abs_diff(g.x, a.x) < 1e-12, "Gram-Schmidt form: same P, V and x (" + num(d) + ")");
        Vector ratio;
        for (unsigned seed = 0; seed < 11; ++seed) {
            const Matrix H = with_condition(60, 20, 1e12, 70 + 3 * seed);
            const Vector xs = random_vector(20, 80 + seed), h = matvec(H, xs);
            o.dep_tol = 0;
            ImplicitQrOptions p;
            p.dep_tol = 0;
            ratio.push_back(rel_err(implicit_qr_least_squares(H, h, p).x, xs) / rel_err(implicit_qr_least_squares(H, h, o).x, xs));
        }
        std::sort(ratio.begin(), ratio.end());
        check(ratio[5] > 1.5, "cond 1e12: error smaller by a factor " + num(ratio[5]) + " (median of 11 matrices)");
    }
    return finish();
}

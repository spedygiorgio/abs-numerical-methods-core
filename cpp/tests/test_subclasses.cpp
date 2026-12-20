// test_subclasses.cpp - Phase 2: every named subclass of the ABS class must reproduce the
// behaviour that THEORY promises for it, checked against independent textbook references.
//
//   * Hestenes-Stiefel parameters  ==  conjugate gradients (CG), iterate by iterate
//   * GMRES parameters             ==  minimum residual over the Krylov space, step by step
//   * Huang                        ==  minimum-norm solution; p_i orthogonal; ||x_i|| increasing
//   * weighted Huang               ==  x = G^-1 A^T (A G^-1 A^T)^-1 b   (G-norm minimal solution)
//   * implicit QR + reprojection   ==  v_i orthogonal, p_i A^T A-conjugate
#include "testing.hpp"
using namespace absla;
using namespace testing;

// Textbook conjugate gradients from x0 = 0, returning the iterate after k steps.
static Vector cg_reference(const Matrix& A, const Vector& b, int k) {
    const std::size_t n = b.size();
    Vector x(n, 0.0), r = b, p = b;
    double rr = dot(r, r);
    for (int it = 0; it < k && rr > 1e-300; ++it) {
        Vector Ap = matvec(A, p);
        const double a = rr / dot(p, Ap);
        for (std::size_t i = 0; i < n; ++i) { x[i] += a * p[i]; r[i] -= a * Ap[i]; }
        const double rr2 = dot(r, r);
        for (std::size_t i = 0; i < n; ++i) p[i] = r[i] + (rr2 / rr) * p[i];
        rr = rr2;
    }
    return x;
}

// Largest |cos(angle)| between two different vectors of a list (0 means mutually orthogonal).
static double max_cos(const std::vector<Vector>& L, const Matrix* M = nullptr) {
    double w = 0;
    for (std::size_t i = 0; i < L.size(); ++i)
        for (std::size_t j = 0; j < i; ++j) {
            Vector Li = M ? matvec(*M, L[i]) : L[i];  // optional inner product <x,y> = x^T M y
            w = std::max(w, std::fabs(dot(L[j], Li)) / (norm(L[i]) * norm(L[j])));
        }
    return w;
}

int main() {
    // ---- Hestenes-Stiefel == CG --------------------------------------------------------------
    {
        const std::size_t n = 12;
        Matrix A = spd_matrix(n, 11);
        Vector b = random_vector(n, 12);
        double worst = 0;
        for (int k = 1; k <= 8; ++k) {
            GenericResult g = solve_generic(A, b, params::hestenes_stiefel(), {}, {}, k);
            worst = std::max(worst, max_abs_diff(g.x, cg_reference(A, b, k)));
        }
        check(worst < 1e-8, "Hestenes-Stiefel iterates 1..8 equal textbook CG (max diff " + num(worst) + ")");
        GenericResult full = solve_generic(A, b, params::hestenes_stiefel());
        check(residual_norm(A, full.x, b) < 1e-8, "Hestenes-Stiefel finishes with a solution");
        // the search directions p_i must be A-conjugate
        double conj = max_cos(full.P, &A);
        check(conj < 1e-8, "Hestenes-Stiefel directions are A-conjugate (" + num(conj) + ")");
    }

    // ---- GMRES: residual is the minimum over the Krylov space --------------------------------
    {
        const std::size_t n = 12;
        Matrix A = well_conditioned(n, 21, 2.0);  // nonsymmetric
        Vector b = random_vector(n, 22);
        double worst = 0;
        for (int k = 1; k <= 6; ++k) {
            GenericResult g = solve_generic(A, b, params::gmres(), {}, {}, k);
            // Krylov basis K = [b, Ab, ..., A^(k-1) b]; minimise ||b - A K y||
            Matrix K(n, k), AK(n, k);
            Vector v = b;
            for (int j = 0; j < k; ++j) {
                Vector w = matvec(A, v);
                for (std::size_t i = 0; i < n; ++i) { K(i, j) = v[i]; AK(i, j) = w[i]; }
                v = w;
            }
            Vector y = ref::qr_least_squares(AK, b);
            Vector xk = matvec(K, y);
            const double best = residual_norm(A, xk, b), got = residual_norm(A, g.x, b);
            worst = std::max(worst, (got - best) / (best + 1e-300));
        }
        check(worst < 1e-6, "GMRES parameters give the Krylov minimum residual for k=1..6 (rel. excess " + num(worst) + ")");
    }

    // ---- Huang: minimum norm, orthogonal directions ------------------------------------------
    {
        Matrix A = random_matrix(5, 12, 31);  // underdetermined
        Vector b = random_vector(5, 32);
        GenericResult g = solve_generic(A, b, params::huang());
        Vector y = ref::lu_solve(matmul(A, transpose(A)), b);  // (A A^T) y = b
        Vector xmin = matTvec(A, y);                            // x = A^T y
        check(max_abs_diff(g.x, xmin) < 1e-9, "Huang gives the minimum-norm solution A^T (A A^T)^-1 b");
        double orth = max_cos(g.P);
        check(orth < 1e-9, "Huang search directions are mutually orthogonal (" + num(orth) + ")");
        // norms of the iterates grow monotonically (x_i is the min-norm solution of the first i equations)
        double prev = 0; bool mono = true;
        for (std::size_t k = 1; k <= 5; ++k) {
            double nn = norm(solve_generic(A, b, params::huang(), {}, {}, k).x);
            if (nn < prev - 1e-12) mono = false;
            prev = nn;
        }
        check(mono, "Huang iterate norms are non-decreasing");
    }

    // ---- weighted Huang: G-norm minimal solution ---------------------------------------------
    {
        Matrix A = random_matrix(4, 9, 41);
        Vector b = random_vector(4, 42);
        Matrix Ginv = spd_matrix(9, 43);  // plays the role of G^-1 (any SPD matrix)
        GenericResult g = solve_generic(A, b, params::weighted_huang(Ginv));
        Matrix GiAt = matmul(Ginv, transpose(A));
        Vector y = ref::lu_solve(matmul(A, GiAt), b);
        Vector xw = matvec(GiAt, y);  // x = G^-1 A^T (A G^-1 A^T)^-1 b
        check(max_abs_diff(g.x, xw) < 1e-8, "weighted Huang equals G^-1 A^T (A G^-1 A^T)^-1 b");
    }

    // ---- implicit QR with reprojection -------------------------------------------------------
    {
        const std::size_t n = 10;
        Matrix A = well_conditioned(n, 51, 3.0);
        Vector b = random_vector(n, 52);
        Options opt; opt.reprojections = 1;
        GenericResult g = solve_generic(A, b, params::implicit_qr(), opt);
        check(residual_norm(A, g.x, b) < 1e-9, "implicit QR solves the system");
        double ov = max_cos(g.V);
        check(ov < 1e-9, "implicit QR: v_i are orthogonal (" + num(ov) + ")");
    }
    return finish();
}

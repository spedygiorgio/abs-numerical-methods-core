// test_core.cpp - PHASE 1 tests: the general engine, its theoretical invariants, the compact
// implicit LX/LU algorithm, reprojection and ABS iterative refinement.
//
// The "invariants" are properties that the ABS theory (Abaffy-Broyden-Spedicato 1984, Thms 1-4;
// CEJOR 2010 sec. 3.1) guarantees for EVERY admissible choice of parameters.  Checking them on every
// named algorithm is a strong test that both the engine and each parameter choice are right.
#include "testing.hpp"

using namespace absla;
using namespace testing;

// Forward substitution: solve L y = rhs, L lower triangular (rank x rank).
static Vector forward(const Matrix& L, const Vector& rhs) {
    Vector y(rhs.size());
    for (std::size_t i = 0; i < rhs.size(); ++i) {
        double v = rhs[i];
        for (std::size_t j = 0; j < i; ++j) v -= L(i, j) * y[j];
        y[i] = v / L(i, i);
    }
    return y;
}

// Check the ABS invariants of a finished run.  `unit_H1` says H_1 = I (some properties need it).
static void check_invariants(const std::string& name, const Matrix& A, const Vector& b,
                             const GenericResult& r, bool unit_H1, double tol = 1e-8) {
    const std::size_t n = A.cols, rk = r.rank;
    check(r.compatible && !r.breakdown, name + ": compatible, no breakdown " + r.message);

    // (1) the solution solves the system
    check(residual_norm(A, r.x, b) <= tol * (1 + norm(b)), name + ": residual " + num(residual_norm(A, r.x, b)));

    // (2) H A^T V = 0 : the final Abaffian annihilates every used scaled row  u_t = A^T v_t
    double worst = 0;
    for (std::size_t t = 0; t < rk; ++t) {
        double nh = 0;
        for (std::size_t k = 0; k < n; ++k) { double s = dot(r.H.row(k), r.U[t].data(), n); nh += s * s; }
        worst = std::max(worst, std::sqrt(nh) / norm(r.U[t]));
    }
    check(worst <= tol, name + ": H_{m+1} A^T v_t = 0, worst " + num(worst));

    // (3) the lower-triangular implicit factorisation:  v_t^T A p_u = 0 for t < u
    double up = 0, dg = 1e300;
    for (std::size_t t = 0; t < rk; ++t)
        for (std::size_t u = 0; u < rk; ++u) {
            const double val = std::fabs(dot(r.U[t], r.P[u])) / (norm(r.U[t]) * norm(r.P[u]));
            if (t < u) up = std::max(up, val); else if (t == u) dg = std::min(dg, val);
        }
    check(up <= tol && dg > 1e-12, name + ": V^T A P lower triangular, above-diag " + num(up) + ", min diag " + num(dg));

    if (unit_H1) {
        // (4) H is idempotent (H H = H) and its trace equals its rank n - rank
        Matrix HH = matmul(r.H, r.H);
        double e = 0, nH = 0, tr = 0;
        for (std::size_t i = 0; i < n * n; ++i) { e += (HH.data[i] - r.H.data[i]) * (HH.data[i] - r.H.data[i]); nH += r.H.data[i] * r.H.data[i]; }
        for (std::size_t i = 0; i < n; ++i) tr += r.H(i, i);
        check(std::sqrt(e) <= tol * std::max(1.0, std::sqrt(nH)), name + ": H idempotent, ||HH-H|| " + num(std::sqrt(e)));
        check(std::fabs(tr - double(n - rk)) <= 1e-6, name + ": trace(H) = n - rank = " + std::to_string(n - rk));
    }

    // (5) general solution: x + H^T q solves the system for any q
    const Vector q = random_vector(n, 99);
    check(residual_norm(A, r.with_null_component(q), b) <= tol * (1 + norm(b)) * 10, name + ": x + H^T q is a solution");

    // (6) square nonsingular: A^{-1} = P L^{-1} V^T
    if (A.rows == n && rk == n) {
        Matrix L(n, n);
        for (std::size_t t = 0; t < n; ++t) for (std::size_t u = 0; u <= t; ++u) L(t, u) = dot(r.U[t], r.P[u]);
        double err = 0;
        for (std::size_t j = 0; j < n; ++j) {
            Vector y(n);
            for (std::size_t t = 0; t < n; ++t) y[t] = r.V[t][j];     // V^T e_j
            const Vector z = forward(L, y);                            // L^{-1} V^T e_j
            Vector col(n, 0.0);                                        // P z
            for (std::size_t u = 0; u < n; ++u) for (std::size_t c = 0; c < n; ++c) col[c] += r.P[u][c] * z[u];
            Vector Acol = matvec(A, col);
            Acol[j] -= 1.0;
            err = std::max(err, norm(Acol));
        }
        check(err <= 1e-7, name + ": A^{-1} = P L^{-1} V^T, error " + num(err));
    }
}

int main() {
    const std::size_t n = 20;
    const Matrix A = well_conditioned(n, 1);
    const Vector xs = random_vector(n, 2);
    const Vector b = matvec(A, xs);
    const Matrix S = spd_matrix(n, 3);
    const Vector bS = matvec(S, xs);

    std::printf("== 1. invariants of the general ABS class, for every named algorithm ==\n");
    check_invariants("implicit LU", A, b, solve_generic(A, b, params::implicit_lu()), true);
    check_invariants("implicit LX", A, b, solve_generic(A, b, params::implicit_lu_pivot()), true);
    check_invariants("Huang", A, b, solve_generic(A, b, params::huang()), true);
    {   Options o; o.reprojections = 1;
        check_invariants("modified Huang", A, b, solve_generic(A, b, params::huang(), o), true); }
    {   Matrix G = spd_matrix(n, 5);  // H_1 = G^{-1}: build G^{-1} column by column with the LU reference
        Matrix Gi(n, n);
        for (std::size_t j = 0; j < n; ++j) { Vector c = ref::lu_solve(G, unit(n, j)); for (std::size_t i = 0; i < n; ++i) Gi(i, j) = c[i]; }
        for (std::size_t i = 0; i < n; ++i) for (std::size_t j = i + 1; j < n; ++j) { double a = 0.5 * (Gi(i, j) + Gi(j, i)); Gi(i, j) = Gi(j, i) = a; }
        check_invariants("weighted Huang", A, b, solve_generic(A, b, params::weighted_huang(Gi)), false); }
    check_invariants("ABS Cholesky (SPD)", S, bS, solve_generic(S, bS, params::abs_cholesky()), true);
    check_invariants("implicit QR", A, b, solve_generic(A, b, params::implicit_qr()), true);
    check_invariants("optimally stable Huang", A, b, solve_optimally_stable(A, b, params::os_huang()), true);
    check_invariants("optimally stable Craig", A, b, solve_optimally_stable(A, b, params::craig()), true);

    std::printf("\n== 2. compact implicit LX / LU ==\n");
    {
        ImplicitOptions io; io.factors = true; io.null_space = true;
        auto c = solve_implicit(A, b, io);
        auto d = solve_generic(A, b, params::implicit_lu_pivot());
        check(max_abs_diff(c.x, d.x) < 1e-9, "compact LX == dense LX, diff " + num(max_abs_diff(c.x, d.x)));
        check(c.rank == n && c.compatible, "compact LX: full rank");
        // factors: A^{-1} = P L^{-1}
        Matrix X = c.inverse();
        Matrix AX = matmul(A, X);
        double e = 0;
        for (std::size_t i = 0; i < n; ++i) for (std::size_t j = 0; j < n; ++j) e = std::max(e, std::fabs(AX(i, j) - (i == j)));
        check(e < 1e-9, "compact LX: A^{-1} = P L^{-1}, error " + num(e));
        // L is lower triangular
        double up = 0;
        for (std::size_t t = 0; t < n; ++t) for (std::size_t u = t + 1; u < n; ++u) up = std::max(up, std::fabs(c.L(t, u)));
        check(up == 0.0, "compact LX: L is lower triangular by construction");
    }
    {
        // Underdetermined 8 x 20: a null space of dimension 12, basic solution, A Z = 0.
        Matrix B = random_matrix(8, 20, 7);
        Vector xb = random_vector(20, 8), bb = matvec(B, xb);
        ImplicitOptions io; io.null_space = true; io.factors = true;
        auto c = solve_implicit(B, bb, io);
        check(c.rank == 8 && c.Z.cols == 12 && residual_norm(B, c.x, bb) < 1e-10, "underdetermined: rank 8, null space dim 12, solves");
        Matrix BZ = matmul(B, c.Z);
        double e = 0; for (double v : BZ.data) e = std::max(e, std::fabs(v));
        check(e < 1e-10, "A Z = 0 for the computed null space basis, max " + num(e));
        std::size_t nz = 0; for (double v : c.x) if (v != 0.0) ++nz;
        check(nz <= 8, "basic solution has at most `rank` nonzeros");
        Vector q = random_vector(12, 9), y = c.x;
        for (std::size_t j = 0; j < 12; ++j) for (std::size_t i = 0; i < 20; ++i) y[i] += c.Z(i, j) * q[j];
        check(residual_norm(B, y, bb) < 1e-9, "x + Z q is a solution too");
    }
    {
        // Overdetermined compatible 30 x 10, and a rank deficient square matrix (duplicate row/column combination)
        Matrix B = random_matrix(30, 10, 11);
        Vector xb = random_vector(10, 12), bb = matvec(B, xb);
        auto c = solve_implicit(B, bb);
        check(c.rank == 10 && c.dependent_rows.size() == 20 && max_abs_diff(c.x, xb) < 1e-9, "overdetermined compatible: 20 dependent rows detected");
        Matrix D = random_matrix(6, 6, 13);
        for (std::size_t j = 0; j < 6; ++j) D(4, j) = D(0, j) - 2 * D(1, j);
        Vector bd = random_vector(6, 14); bd[4] = bd[0] - 2 * bd[1];
        auto cd = solve_implicit(D, bd);
        check(cd.rank == 5 && cd.compatible && residual_norm(D, cd.x, bd) < 1e-10, "rank-deficient compatible square system");
        bd[4] += 1.0;
        check(!solve_implicit(D, bd).compatible, "rank-deficient incompatible system detected");
    }
    {
        // Implicit LU without pivoting breaks down on a zero pivot; LX does not.
        Matrix Z = A; Z(0, 0) = 0.0;
        ImplicitOptions lu; lu.pivoting = Pivoting::None;
        auto bad = solve_implicit(Z, matvec(Z, xs), lu);
        auto good = solve_lx(Z, matvec(Z, xs));
        check(bad.breakdown, "implicit LU: zero pivot is reported (breakdown)");
        check(!good.breakdown && max_abs_diff(good.x, xs) < 1e-9, "implicit LX: solves the same matrix");
        auto ok = solve_implicit(A, b, lu);
        check(!ok.breakdown && max_abs_diff(ok.x, xs) < 1e-9, "implicit LU: fine on a strongly nonsingular matrix");
    }

    std::printf("\n== 3. reprojection (modified Huang trick) ==\n");
    {
        // Hilbert-like ill-conditioned matrix: classical Gram-Schmidt (Huang) loses orthogonality,
        // one reprojection (modified Huang) keeps it.
        const std::size_t k = 10;
        Matrix Hh(k, k);
        for (std::size_t i = 0; i < k; ++i) for (std::size_t j = 0; j < k; ++j) Hh(i, j) = 1.0 / double(i + j + 1);
        Vector bh = matvec(Hh, Vector(k, 1.0));
        auto orth = [&](int rep) {
            Options o; o.reprojections = rep; o.dep_tol = 1e-14;
            auto r = solve_generic(Hh, bh, params::huang(), o);
            double e = 0;
            for (std::size_t i = 0; i < r.P.size(); ++i) for (std::size_t j = i + 1; j < r.P.size(); ++j)
                e = std::max(e, std::fabs(dot(r.P[i], r.P[j])) / (norm(r.P[i]) * norm(r.P[j])));
            return e;
        };
        const double e0 = orth(0), e1 = orth(1);
        check(e1 < e0, "Hilbert 10x10: loss of orthogonality " + num(e0) + " (Huang) -> " + num(e1) + " (1 reprojection)");
    }

    std::printf("\n== 4. ABS iterative refinement ==\n");
    {
        // An ill-conditioned system: implicit LU on a Hilbert-like matrix, then refine.
        const std::size_t k = 9;
        Matrix Hh(k, k);
        for (std::size_t i = 0; i < k; ++i) for (std::size_t j = 0; j < k; ++j) Hh(i, j) = 1.0 / double(i + j + 1);
        Vector bh = matvec(Hh, Vector(k, 1.0));
        Options o; o.dep_tol = 1e-16;
        auto r = solve_generic(Hh, bh, params::implicit_lu_pivot(), o);
        const double before = residual_norm(Hh, r.x, bh);
        const double after = refine(Hh, bh, r, 1);
        // Both residuals are at rounding level (~1e-16); with fused multiply-add (-march=native) they can swap
        // order by a few ulp, so "not larger" is tested up to 1e-14 instead of exactly.
        check(after <= std::max(before, 1e-14), "refinement does not increase the residual: " + num(before) + " -> " + num(after));
        check(after < 1e-13, "after one sweep the residual is at rounding level: " + num(after));
    }
    return finish();
}

// kkt.hpp - equality-constrained quadratic programming (KKT systems) solved with ABS methods.
//
// THE PROBLEM
//      minimise   1/2 p^T G p - g^T p        subject to   C p = c
//   G is n x n symmetric, C is k x n (k <= n, full row rank),  p in R^n.
// The optimality (Karush-Kuhn-Tucker) conditions form the symmetric INDEFINITE linear system
//      [ G  C^T ] [ p      ]   [ g ]
//      [ C   0  ] [ lambda ] = [ c ]          i.e.   G p + C^T lambda = g ,   C p = c.
//
// TWO WAYS TO SOLVE IT (Spedicato, Bodon, Del Popolo, Mahdavi-Amiri; JCAM 124 (2000) section 7)
//
//  (1) solve_kkt_full():  apply implicit LX to the whole (n+k) x (n+k) KKT matrix.  Simple, robust,
//      but the cost grows with (n+k)^3 and the structure is ignored.
//
//  (2) solve_kkt_null_space():  the NULL-SPACE method, whose ingredients all come out of ONE run of
//      the compact implicit LX on the constraints C p = c:
//        * a particular solution p0 of  C p = c;
//        * a basis Z of Null(C)  (columns of Z):  C Z = 0;
//        * the implicit factors  C P = L  (L lower triangular, P = search directions).
//      Every feasible point is  p = p0 + Z q.  Substituting in the objective gives the REDUCED
//      system (the "A2" step of the paper)
//              (Z^T G Z) q = Z^T (g - G p0),
//      which is small (n-k unknowns) and symmetric positive definite when G is positive definite on
//      Null(C).  The multipliers then follow from  C^T lambda = g - G p  by the triangular system
//      (the "B2" step)                 L^T lambda = P^T (g - G p).
#pragma once
#include "implicit_lx.hpp"

namespace absla {

struct KktResult {
    Vector p;                  // the minimiser
    Vector lambda;             // the Lagrange multipliers (size k; zero for redundant constraints)
    std::size_t rank = 0;      // rank of C found (= number of independent constraints)
    bool compatible = true;    // false if the constraints are incompatible
    double kkt_residual = 0;   // max-norm of the KKT residual, a built-in a posteriori check: large if
                               // there is no stationary point (see message)
    std::string message;
};

namespace detail {
// Max-norm of the KKT residual  [G p + C^T lambda - g ; C p - c].
inline double kkt_residual(const Matrix& G, const Vector& g, const Matrix& C, const Vector& c,
                           const Vector& p, const Vector& lambda) {
    Vector r1 = matvec(G, p), r2 = matvec(C, p);
    Vector Ctl = matTvec(C, lambda);
    double w = 0;
    for (std::size_t i = 0; i < r1.size(); ++i) w = std::max(w, std::fabs(r1[i] + Ctl[i] - g[i]));
    for (std::size_t i = 0; i < r2.size(); ++i) w = std::max(w, std::fabs(r2[i] - c[i]));
    return w;
}

// Rounding error of the rows of Z^T G Z, for deciding that a row is zero; Zt holds the columns of Z as rows.
// The error is some units of eps times the size of the terms that are added, here their root sum of squares.
// The entries of Z are rounded too: one that should be zero is a rounding error of the largest in its column.
inline Vector reduced_matrix_noise(const Matrix& G, const Matrix& Zt) {
    const std::size_t n = G.rows, nz = Zt.rows;
    Vector size(n), terms(n), column(nz), noise(nz), error(nz);      // error[i]: of the entries of column i of Z
    for (std::size_t i = 0; i < nz; ++i)
        for (std::size_t j = 0; j < n; ++j) error[i] = std::max(error[i], 1e-15 * std::fabs(Zt(i, j)));
    for (std::size_t j = 0; j < n; ++j) {
        for (std::size_t i = 0; i < nz; ++i) column[i] = Zt(i, j) != 0 ? std::fabs(Zt(i, j)) + error[i] : 0.0;
        size[j] = norm(column);                                      // row j of Z
    }
    Vector product(n);
    for (std::size_t j = 0; j < n; ++j) {
        for (std::size_t l = 0; l < n; ++l) terms[l] = G(j, l) * size[l];
        product[j] = norm(terms);                                    // row j of G Z
    }
    for (std::size_t i = 0; i < nz; ++i) {
        for (std::size_t j = 0; j < n; ++j) terms[j] = Zt(i, j) != 0 ? (1e-14 * std::fabs(Zt(i, j)) + error[i]) * product[j] : 0.0;
        const double t = norm(terms);
        noise[i] = std::isfinite(t) ? t : 0.0;
    }
    return noise;
}
}  // namespace detail

// ---------------------------------------------------------------------------------------------
// (1) Direct method: implicit LX on the full KKT matrix.
// ---------------------------------------------------------------------------------------------
inline KktResult solve_kkt_full(const Matrix& G, const Vector& g, const Matrix& C, const Vector& c) {
    const std::size_t n = G.rows, k = C.rows, N = n + k;
    Matrix K(N, N, 0.0);
    Vector rhs(N);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) K(i, j) = G(i, j);
        for (std::size_t j = 0; j < k; ++j) K(i, n + j) = C(j, i);   // C^T block
        rhs[i] = g[i];
    }
    for (std::size_t j = 0; j < k; ++j) {
        for (std::size_t i = 0; i < n; ++i) K(n + j, i) = C(j, i);   // C block
        rhs[n + j] = c[j];
    }
    ImplicitResult s = solve_implicit(K, rhs);
    KktResult out;
    out.compatible = s.compatible;
    out.rank = s.rank;
    out.p.assign(s.x.begin(), s.x.begin() + n);
    out.lambda.assign(s.x.begin() + n, s.x.end());
    out.kkt_residual = detail::kkt_residual(G, g, C, c, out.p, out.lambda);
    return out;
}

// ---------------------------------------------------------------------------------------------
// (2) Null-space method with the ABS factors (see the header comment).
// ---------------------------------------------------------------------------------------------
inline KktResult solve_kkt_null_space(const Matrix& G, const Vector& g, const Matrix& C, const Vector& c) {
    const std::size_t n = G.rows;
    KktResult out;
    // Step 1: ONE run of the compact implicit LX on  C p = c  gives p0, Z, P and L.
    ImplicitOptions opt;
    opt.factors = true;
    opt.null_space = true;
    ImplicitResult s = solve_implicit(C, c, opt);
    out.rank = s.rank;
    out.lambda.assign(C.rows, 0.0);
    if (!s.compatible) {
        out.compatible = false;
        out.message = "the constraints C p = c are incompatible";
        return out;
    }
    const std::size_t nz = s.Z.cols;   // dimension of the null space = n - rank
    // Step 2: reduced system  (Z^T G Z) q = Z^T (g - G p0).
    Vector gp0 = matvec(G, s.x), rhs(n);
    for (std::size_t i = 0; i < n; ++i) rhs[i] = g[i] - gp0[i];
    Vector p = s.x;
    if (nz > 0) {
        Matrix GZ = matmul(G, s.Z);                       // n x nz
        Matrix M = matmul(transpose(s.Z), GZ);            // nz x nz
        Vector red = matTvec(s.Z, rhs);                   // Z^T (g - G p0)
        const Vector noise = detail::reduced_matrix_noise(G, transpose(s.Z));
        for (std::size_t i = 0; i < nz; ++i)
            if (s.rank && norm(M.row(i), nz) <= noise[i]) std::fill(M.row(i), M.row(i) + nz, 0.0);   // only rounding
        ImplicitResult q = solve_implicit(M, red);
        if (q.rank < nz)
            out.message = q.compatible ? "Z^T G Z is singular: the minimiser is not unique"
                                       : "Z^T G Z is singular and there is no stationary point";
        Vector Zq = matvec(s.Z, q.x);
        for (std::size_t i = 0; i < n; ++i) p[i] += Zq[i];
    }
    out.p = p;
    // Step 3: multipliers from  L^T lambda_ind = P^T (g - G p)  (back-substitution, L^T is upper
    // triangular).  Only the independent constraints rows[t] get a multiplier.
    Vector Gp = matvec(G, p), res(n);
    for (std::size_t i = 0; i < n; ++i) res[i] = g[i] - Gp[i];
    Vector d(s.rank);
    for (std::size_t t = 0; t < s.rank; ++t) {
        double v = 0;
        for (std::size_t i = 0; i < n; ++i) v += s.P(i, t) * res[i];
        d[t] = v;
    }
    Vector lam(s.rank);
    for (std::size_t t = s.rank; t-- > 0;) {
        double v = d[t];
        for (std::size_t u = t + 1; u < s.rank; ++u) v -= s.L(u, t) * lam[u];   // (L^T)(t,u) = L(u,t)
        lam[t] = v / s.L(t, t);
    }
    for (std::size_t t = 0; t < s.rank; ++t) out.lambda[s.rows[t]] = lam[t];
    out.kkt_residual = detail::kkt_residual(G, g, C, c, out.p, out.lambda);
    return out;
}

}  // namespace absla

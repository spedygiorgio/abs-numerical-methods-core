// classic.hpp - FAST, FIXED-CHOICE versions of the four classic basic-class ABS methods.
//
// The general engine in core.hpp can run any ABS method but pays for its generality (callbacks,
// copies).  Here the four most important methods of the BASIC class (v_i = e_i, H_1 = I) are
// written directly, in a tight loop, for speed and for easy reading:
//
//   ImplicitLU          z_i = w_i = e_i              Gaussian elimination (LU) in ABS form.
//                       Works only if no zero pivot appears (A "strongly nonsingular"); the
//                       code then falls back to the largest available pivot.
//   ImplicitLUColPivot  z_i = w_i = e_k with k the index of the largest |s_i(k)| among columns
//                       not used yet (= column pivoting, always works).  This is the dense
//                       version of the "implicit LX" method; see implicit_lx.hpp for the
//                       compact, cheaper-in-memory version.
//   Huang               z_i = w_i = a_i              Gram-Schmidt on the rows of A.  With x_1 = 0
//                       the result is the solution of MINIMUM Euclidean norm.  H stays symmetric.
//   ModifiedHuang       Huang with "reprojection": p_i = H_i (H_i a_i) and H_{i+1} = H_i -
//                       p_i p_i^T / (p_i^T p_i).  Mathematically identical to Huang, much more
//                       accurate on ill-conditioned problems (Broyden 1985; Spedicato-Bodon 1993).
//
// All four detect linearly dependent rows (numerical rank) and incompatible systems.
#pragma once
#include "core.hpp"

namespace absla {

enum class Method { ImplicitLU, ImplicitLUColPivot, Huang, ModifiedHuang };

struct Result {
    Vector x;                                  // the solution (minimum-norm for Huang methods)
    std::size_t rank = 0;                      // number of independent rows found
    std::vector<std::size_t> dependent_rows;   // rows skipped as dependent and compatible
    bool compatible = true;                    // false if an incompatible row was found
    std::size_t failed_row = 0;                // first incompatible row (valid if !compatible)
    Matrix H;   // final Abaffian H_{m+1}; rows of H span Null(A); x + H^T q is the general solution
};

// Solve A x = b with one of the four classic methods.  x0 is the starting point (default 0).
inline Result solve(const Matrix& A, const Vector& b, Method method, Options opt = {},
                    Vector x0 = {}) {
    const std::size_t m = A.rows, n = A.cols;
    opt.dep_tol = resolve_tol(opt.dep_tol, m, n);   // negative (auto_tol) -> adaptive value
    if (b.size() != m) throw std::invalid_argument("absla::solve: size of b != rows of A");
    Result res;
    res.x = x0.empty() ? Vector(n, 0.0) : std::move(x0);
    if (res.x.size() != n) throw std::invalid_argument("absla::solve: size of x0 != cols of A");

    Matrix H = Matrix::identity(n);
    std::vector<char> used(n, 0);   // implicit LU/LX: which column indices were already used as pivots
    Vector s(n), p(n), q(n);        // s = H a_i,  p = search direction,  q = H^T w
    Vector row(n);
    double largest_x = norm(res.x);  // see equation_holds
    std::size_t next_unit = 0;      // implicit LU without pivoting walks the columns in order

    for (std::size_t i = 0; i < m; ++i) {
        // The i-th equation a^T x = b_i, times a power of 2 that brings a close to norm 1: it changes nothing
        // but keeps the squares below from overflowing.
        const double f = detail::scale_to_one(norm(A.row(i), n)), bi = f * b[i];
        for (std::size_t c = 0; c < n; ++c) row[c] = f * A(i, c);
        const double* a = row.data();
        for (std::size_t r = 0; r < n; ++r) s[r] = dot(H.row(r), a, n); // s = H a
        const double ri = dot(a, res.x.data(), n) - bi;              // violation of equation i
        const double na = norm(a, n);
        double ns = norm(s.data(), n);
        if (method == Method::ModifiedHuang) {
            // Reprojection: p = H s.  Its norm is the most reliable "is the row dependent?" test.
            for (std::size_t r = 0; r < n; ++r) p[r] = dot(H.row(r), s.data(), n);
            ns = norm(p.data(), n);
        }

        // Dependent row?  (After n independent rows H is zero, so every further row is dependent.)
        if (res.rank == n || ns <= opt.dep_tol * std::max(na, 1e-300)) {
            if (detail::equation_holds(ri, bi, na, norm(res.x), opt.res_tol, largest_x)) {
                res.dependent_rows.push_back(i);  // redundant and compatible: skip
                continue;
            }
            res.compatible = false;               // dependent but violated: no solution
            res.failed_row = i;
            break;
        }

        // Choose the search direction p = H^T z and q = H^T w (here always w = z).
        switch (method) {
            case Method::ImplicitLU:
            case Method::ImplicitLUColPivot: {
                std::size_t k;  // the pivot column: z = w = e_k
                if (method == Method::ImplicitLU) {
                    while (next_unit < n && used[next_unit]) ++next_unit;
                    k = next_unit;
                    if (std::fabs(s[k]) <= opt.dep_tol * na) {
                        // zero pivot: plain implicit LU breaks down, use the largest instead
                        double best = -1;
                        for (std::size_t j = 0; j < n; ++j)
                            if (!used[j] && std::fabs(s[j]) > best) best = std::fabs(s[j]), k = j;
                    }
                } else {
                    double best = -1;  // column pivoting: the largest |s_k| among unused columns
                    k = 0;
                    for (std::size_t j = 0; j < n; ++j)
                        if (!used[j] && std::fabs(s[j]) > best) best = std::fabs(s[j]), k = j;
                }
                used[k] = 1;
                for (std::size_t c = 0; c < n; ++c) p[c] = H(k, c);  // p = H^T e_k = k-th row of H
                q = p;
                break;
            }
            case Method::Huang:
                p = s;   // H is symmetric, so H^T a = H a = s
                q = p;
                break;
            case Method::ModifiedHuang:
                q = p;   // p was already computed above
                break;
        }

        // Step along p so that equation i becomes satisfied:  x <- x - alpha p,  alpha = r_i / a^T p
        const double alpha = ri / dot(a, p.data(), n);
        for (std::size_t c = 0; c < n; ++c) res.x[c] -= alpha * p[c];
        largest_x = std::max(largest_x, norm(res.x));

        // Update the Abaffian:  H <- H - s q^T / denom, with denom = q^T a (= w^T s)
        // (modified Huang uses  H <- H - p p^T / p^T p , which keeps H an orthogonal projector)
        const double denom = (method == Method::ModifiedHuang) ? dot(p.data(), p.data(), n)
                                                               : dot(q.data(), a, n);
        const Vector& u = (method == Method::ModifiedHuang) ? p : s;
        for (std::size_t r = 0; r < n; ++r) {
            const double t = u[r] / denom;
            if (t == 0.0) continue;
            double* Hr = H.row(r);
            for (std::size_t c = 0; c < n; ++c) Hr[c] -= t * q[c];
        }
        ++res.rank;
    }
    res.H = std::move(H);
    return res;
}

}  // namespace absla

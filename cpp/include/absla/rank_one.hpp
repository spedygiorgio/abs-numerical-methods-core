// rank_one.hpp - the general solution of  (A + u v^T) x = b  from the ABS solution of  A x = b.
//
// THE PROBLEM
//   A x = b (m equations, n unknowns) has been solved by any method of the scaled ABS class.  Then the
//   matrix changes by a term of rank one, A' = A + u v^T:  one row changes (u = e_i), one column
//   changes (v = e_j), or a quasi-Newton correction is added.  We want the new general solution
//   without processing the equations again:  O(m n + n^2) operations instead of O(m n^2).
//
// THE METHOD  (K. Amini, "Solving rank one revised linear systems by the scaled ABS method",
//              ANZIAM J. 46 (2004) 225-236, Algorithm 1; k_i in the paper is v_i in this library)
//   Put  t = v^T x.  Then  (A + u v^T) x = b  is the same as the two conditions
//          A x = b - t u        (1)              v^T x = t        (2)
//   The search directions p_i and scaling vectors v_i of the first solve still solve (1), for every t:
//          x(t) = r2 + t r1 + H^T q,     A r1 = -u,   A r2 = b,    H = final Abaffian, q arbitrary.
//   Condition (2) becomes, with  s = H v  and  sigma = 1 - v^T r1,
//          sigma t - s^T q = v^T r2                                                            (3)
//   One scalar equation in t and q.  If it can be solved for one of them, the rest stays free:
//     * solve (3) for t   (possible if sigma != 0):   t = (v^T r2 + s^T q) / sigma;
//     * solve (3) for the part of q along s  (possible if s != 0):  t stays free.  This is one more
//       ABS step, with the equation v^T x = t and the search direction p = H^T s;
//     * sigma = 0 and s = 0:  the rank drops by one.  No solution if v^T r2 != 0; otherwise t is
//       free and r1 is a new direction of the null space.
//
// ONE CHANGE WITH RESPECT TO THE PAPER
//   The paper decides with a zero test: whenever s != 0 it takes the second way.  If v is ALMOST a
//   combination of the rows of A, s is tiny but not zero, and that way divides by its square even when
//   sigma is a perfectly good pivot.  RankOnePivot::Balanced (the default) takes the larger of the
//   two pivots, in the sense explained in the code; RankOnePivot::Paper follows the paper literally.
//
// LIMITS
//   * The result is the general solution of the new system, not a new set of ABS vectors (p_i, v_i), so
//     it cannot be the starting point of another call.  For a SEQUENCE of changes use
//     IncrementalLx::rank_one_update (incremental.hpp), which keeps its table up to date.
//   * x is a solution, not the one of minimum norm, even when the first solve used Huang's method.
#pragma once
#include "core.hpp"

namespace absla {

enum class RankOnePivot {
    Balanced,   // compare the two pivots (default)
    Paper       // Amini's Algorithm 1: use s whenever it is not zero
};

enum class RankOneStatus {
    Solved,       // x and H describe all the solutions
    RankReduced,  // the same, and A' has one independent row less than A
    Incompatible  // A' x = b has no solution
};

struct RankOneResult {
    RankOneStatus status = RankOneStatus::Solved;
    Vector x;              // a solution of (A + u v^T) x = b
    Matrix H;              // its ROWS span Null(A + u v^T); n or n+1 rows, not all independent
    std::size_t rank = 0;  // rank of A + u v^T
    double sigma = 0;      // 1 - v^T r1  (for A square: det(A') / det(A))
    double s_norm = 0;     // ||H v||:  zero when v is a combination of the rows of A

    // Any other solution:  x + H^T q,  q with H.rows entries.
    Vector with_null_component(const Vector& q) const {
        Vector y = matTvec(H, q);
        for (std::size_t j = 0; j < y.size(); ++j) y[j] += x[j];
        return y;
    }
};
using RankOneSolution [[deprecated("renamed RankOneResult")]] = RankOneResult;   // name until 2.0.0

// General solution of  (A + u v^T) x = b.
//   A    the ORIGINAL matrix                 solved   result of solve_generic(A, ., ...)
//   b    the right-hand side; it may differ from the one of the first solve (Remark 1 of the paper)
//   opt  dep_tol decides when s or sigma count as zero, res_tol when a residual does
inline RankOneResult solve_rank_one_revised(const Matrix& A, const GenericResult& solved, const Vector& b,
                                              const Vector& u, const Vector& v,
                                              RankOnePivot pivot = RankOnePivot::Balanced, Options opt = {}) {
    const std::size_t m = A.rows, n = A.cols;
    if (b.size() != m || u.size() != m || v.size() != n || solved.x.size() != n || solved.H.rows != n)
        throw std::invalid_argument("absla::solve_rank_one_revised: wrong sizes");
    if (!solved.compatible || solved.breakdown)
        throw std::invalid_argument("absla::solve_rank_one_revised: the first system was not solved");
    opt.dep_tol = resolve_tol(opt.dep_tol, m, n);

    // Solve A y = c reusing the ABS vectors (step 2 of Algorithm 1), starting from y.  It works on the
    // correction, d with A d = A y - c, so that a second sweep is a step of iterative refinement.
    auto resolve = [&](Vector y, const Vector& c) {
        for (int sweep = 0; sweep < 2; ++sweep) {
            Vector r = matvec(A, y), d(n, 0.0);
            for (std::size_t i = 0; i < m; ++i) r[i] -= c[i];
            for (std::size_t k = 0; k < solved.P.size(); ++k) {
                const double alpha = (dot(solved.U[k], d) - dot(solved.V[k], r)) / dot(solved.U[k], solved.P[k]);
                for (std::size_t j = 0; j < n; ++j) d[j] -= alpha * solved.P[k][j];
            }
            for (std::size_t j = 0; j < n; ++j) y[j] -= d[j];
        }
        return y;
    };
    // Is A y = c up to rounding?  It can only fail when A has dependent rows (they were skipped).
    const double normA = norm(A.data.data(), A.data.size());
    auto holds = [&](const Vector& y, const Vector& c) {
        return residual_norm(A, y, c) <= opt.res_tol * std::max(normA * norm(y) + norm(c), 1e-300);
    };

    Vector minus_u = u;
    for (double& t : minus_u) t = -t;
    const Vector r1 = resolve(Vector(n, 0.0), minus_u), r2 = resolve(solved.x, b);
    const Vector s = matvec(solved.H, v), p = matTvec(solved.H, s);
    const double vr1 = dot(v, r1), vr2 = dot(v, r2);

    RankOneResult res;
    res.x = r2;
    res.H = solved.H;
    res.rank = solved.rank;
    res.sigma = 1.0 - vr1;
    res.s_norm = norm(s);
    // H is not normalised when H_1 != I, so s is compared with ||H|| ||v||.
    const double normH = norm(res.H.data.data(), res.H.data.size());
    const bool s_zero = solved.rank == n || res.s_norm <= opt.dep_tol * std::max(normH, 1e-300) * norm(v) ||
                        res.s_norm == 0.0;
    const bool sigma_zero = std::fabs(res.sigma) <= opt.dep_tol * (1.0 + norm(v) * norm(r1));
    const bool vr2_zero = std::fabs(vr2) <= opt.res_tol * std::max(norm(v) * norm(r2), 1e-300);
    const double vp = dot(v, p);            // = s^T s when H is applied to v: the pivot along s

    // Subtract from x the multiple of p that lowers v^T x by `excess`, and take p out of the null
    // space: one ABS step for the equation  v^T x = const.
    auto step_along_p = [&](double excess) {
        for (std::size_t j = 0; j < n; ++j) res.x[j] -= excess / vp * p[j];
        for (std::size_t i = 0; i < n; ++i)               // H <- H - s (H^T s)^T / (s^T s)
            for (std::size_t j = 0; j < n; ++j) res.H(i, j) -= s[i] / vp * p[j];
    };

    // ---- dependent rows in A (not covered by the paper) --------------------------------------------
    if (!holds(r1, minus_u)) {
        // u is not in the range of A, so A x = b - t u is solvable for ONE value of t at most.  The
        // residuals f1 = A r1 + u and f2 = A r2 - b live on the dependent rows: f2 + t f1 = 0 gives t.
        Vector f1 = matvec(A, r1), f2 = matvec(A, r2);
        for (std::size_t i = 0; i < m; ++i) f1[i] += u[i], f2[i] -= b[i];
        const double t = holds(r2, b) ? 0.0 : -dot(f1, f2) / dot(f1, f1);
        for (std::size_t j = 0; j < n; ++j) res.x[j] += t * r1[j];
        Vector rhs = b;
        for (std::size_t i = 0; i < m; ++i) rhs[i] -= t * u[i];
        const double excess = dot(v, res.x) - t;           // x must also satisfy v^T x = t
        if (!s_zero) { step_along_p(excess); ++res.rank; }
        else if (std::fabs(excess) > opt.res_tol * std::max(norm(v) * norm(res.x) + std::fabs(t), 1e-300))
            res.status = RankOneStatus::Incompatible;
        if (!holds(res.x, rhs)) res.status = RankOneStatus::Incompatible;
        return res;
    }
    if (!holds(r2, b)) { res.status = RankOneStatus::Incompatible; return res; }

    // ---- rank drop: cases 1(b) and 1(c) of the paper --------------------------------------------------
    auto append_row = [&](const Vector& row) {
        res.H.data.insert(res.H.data.end(), row.begin(), row.end());
        ++res.H.rows;
    };
    if (s_zero && sigma_zero) {
        --res.rank;
        if (!vr2_zero) { res.status = RankOneStatus::Incompatible; return res; }
        res.status = RankOneStatus::RankReduced;
        append_row(r1);                                    // t is free: r1 joins the null space
        return res;
    }

    // ---- which unknown of (3) to eliminate -------------------------------------------------------------
    // Eliminating t adds multiples of r1 of size |s| |r1| / |sigma| to the null space vectors;
    // eliminating the direction p adds multiples of p of size |sigma| |p| / (v^T p) to r1.  With
    // unit direction p/|p| the two pivots to compare are |sigma| and |r1| (v^T p)/|p|.
    bool eliminate_t = s_zero;
    if (!s_zero && !sigma_zero && pivot == RankOnePivot::Balanced)
        eliminate_t = std::fabs(res.sigma) >= norm(r1) * vp / norm(p);
    if (eliminate_t) {                                     // case 1(a), extended to s != 0
        for (std::size_t j = 0; j < n; ++j) res.x[j] += vr2 / res.sigma * r1[j];
        if (!s_zero)                                       // each row h of H becomes h + (v^T h / sigma) r1
            for (std::size_t i = 0; i < n; ++i)
                for (std::size_t j = 0; j < n; ++j) res.H(i, j) += s[i] / res.sigma * r1[j];
    } else {                                               // case 2
        step_along_p(vr2);
        Vector free_direction = r1;                        // the direction in which t moves
        for (std::size_t j = 0; j < n; ++j) free_direction[j] += res.sigma / vp * p[j];
        append_row(free_direction);
    }
    return res;
}

}  // namespace absla

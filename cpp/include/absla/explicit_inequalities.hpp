// explicit_inequalities.hpp - ALL the solutions of  A x <= b  written with a formula, when m <= n.
//
// THE PROBLEM
//   m linear inequalities  a_i^T x <= b_i  in n >= m unknowns, with A of full row rank.  Such a
//   system always has solutions (a full-rank system A x = y can be solved for any y).  The question
//   here is to describe the whole set of solutions, a polyhedron, and not just to find one point.
//
// THE IDEA
//   x satisfies  A x <= b  exactly when it satisfies  A x = y  for some  y <= b.  An ABS method
//   solves A x = y once and for all, for every y at the same time, because the search vectors p_i and
//   the Abaffian do not depend on the right-hand side.  Writing y = b - gamma with gamma >= 0:
//
//        { x : A x <= b }  =  { x* - R gamma - H^T q   :   gamma >= 0 in R^m,  q free in R^n }   (3.11)
//
//        R  = A_W^{-T}   the right inverse of A that the ABS method builds:  A R = I,  R = P L^{-1}
//        x* = R b        the point where all the inequalities hold as equations
//        H  = H_{m+1}    the final Abaffian; H^T q runs over Null(A)
//
//   In words: start from x*, move inside the solution set of each inequality by an amount gamma_i
//   that is exactly the slack  b_i - a_i^T x,  and move freely in the null space of A.
//   The formula holds for EVERY choice of the ABS parameters with z_i = w_i.
//
// LINEAR PROGRAMMING                              solve_explicit_lp()
//   max c^T x  subject to  A x <= b  is then solved by looking at signs, without any iteration.  Along
//   the formula the objective is   c^T x = c^T x* - u^T gamma - (H c)^T q   with   u = R^T c :
//     H c != 0          q can push the objective to infinity           -> unbounded
//     some u_i < 0      gamma_i can push the objective to infinity     -> unbounded
//     otherwise         optimal value c^T x* = b^T u,  and the optimal points are all the
//                       x* - sum_{u_i = 0} gamma_i R e_i - H^T q
//   u is the vector of Lagrange multipliers: c = A^T u, u >= 0.
//
// TWO DIFFERENCES FROM THE PAPER
//   * The paper multiplies R by  d = |det(W^T H_1 A^T)|  (matrix M = d R).  That factor matters in the
//     companion paper on INTEGER solutions, where it makes M integer.  Over the reals it only
//     rescales gamma, and d overflows for matrices of a few hundred rows.  Here d = 1, so gamma is
//     the vector of slacks and u the vector of multipliers.
//   * The null space is given by a matrix Z with n - m independent columns (the nonzero columns of
//     H^T for the implicit LX) instead of the n x n matrix H.  Same set, no redundant parameters.
//
// WHEN m > n OR THE ROWS ARE DEPENDENT
//   The formula does not exist: the inequalities can also be incompatible.  See linear_inequalities.hpp.
//
// SOURCE
//   Esmaeili, Mahdavi-Amiri, Spedicato, "Explicit ABS solution of a class of linear inequality systems
//   and LP problems", Bull. Iranian Math. Soc. 30 (2004) 21-38 [ESM04].  Formula numbers are the paper's.
#pragma once
#include <algorithm>
#include <stdexcept>
#include <vector>

#include "implicit_lx.hpp"

namespace absla {

// The polyhedron  { x : A x <= b }  in the explicit form   x = vertex - R gamma + Z q,  gamma >= 0.
struct ExplicitPolyhedron {
    bool full_rank = false;   // false: the rows of A are dependent (or m > n), nothing below is valid
    std::size_t rank = 0;     // number of independent rows met before stopping
    Vector vertex;            // x* = R b: all the inequalities are equalities there
    Matrix R;                 // n x m, A R = I
    Matrix Z;                 // n x (n-m), A Z = 0, independent columns

    // The point with slacks gamma (size m, all >= 0 for a solution) and free parameters q (size n-m;
    // an empty q means zero).  Every solution is obtained from exactly one pair (gamma, q).
    Vector point(const Vector& gamma, const Vector& q = {}) const {
        require();
        if (gamma.size() != R.cols || (!q.empty() && q.size() != Z.cols))
            throw std::invalid_argument("absla::ExplicitPolyhedron::point: wrong size of gamma or q");
        Vector x = vertex;
        for (std::size_t j = 0; j < x.size(); ++j) {
            if (R.cols) x[j] -= dot(R.row(j), gamma.data(), R.cols);
            if (!q.empty()) x[j] += dot(Z.row(j), q.data(), Z.cols);
        }
        return x;
    }
    void require() const {
        if (!full_rank) throw std::logic_error("absla::ExplicitPolyhedron: A has no full row rank");
    }
};

// ---------------------------------------------------------------------------------------------
// The right inverse R = A_W^{-T} from the search vectors of ANY ABS method with z_i = w_i
// (Remark 3.4 of the paper).  P has the m search vectors as columns.  Row i of A is brought in by
//        R_i = [ (I - p_i a_i^T / a_i^T p_i) R_{i-1}  |  p_i / a_i^T p_i ]
// i.e. the new column solves "equation i = 1, the previous ones = 0" and the old columns are corrected
// so that they give zero on equation i.  Same result as P L^{-1} with L = A P, 2 n m^2 operations.
// ---------------------------------------------------------------------------------------------
inline Matrix right_inverse_from_directions(const Matrix& A, const Matrix& P) {
    const std::size_t m = A.rows, n = A.cols;
    if (P.rows != n || P.cols != m)
        throw std::invalid_argument("absla::right_inverse_from_directions: P must be n x m");
    // Work on the transpose, whose rows are the columns of R: they are contiguous in memory.
    Matrix Rt(m, n);
    Vector p(n);
    for (std::size_t i = 0; i < m; ++i) {
        for (std::size_t j = 0; j < n; ++j) p[j] = P(j, i);
        const double delta = dot(A.row(i), p.data(), n);     // delta_i = a_i^T p_i
        if (delta == 0) throw std::domain_error("absla::right_inverse_from_directions: a_i^T p_i = 0");
        for (double& v : p) v /= delta;
        for (std::size_t t = 0; t < i; ++t) {
            const double f = dot(A.row(i), Rt.row(t), n);
            for (std::size_t j = 0; j < n; ++j) Rt(t, j) -= f * p[j];
        }
        for (std::size_t j = 0; j < n; ++j) Rt(i, j) = p[j];
    }
    return transpose(Rt);
}

// All the solutions of A x <= b, m <= n, computed with the implicit LX algorithm.
inline ExplicitPolyhedron explicit_solution(const Matrix& A, const Vector& b, double dep_tol = 1e-10) {
    const std::size_t m = A.rows, n = A.cols;
    if (b.size() != m) throw std::invalid_argument("absla::explicit_solution: size of b != rows of A");
    ExplicitPolyhedron out;
    if (m > n) return out;                       // more inequalities than unknowns: rank < m for sure
    ImplicitOptions opt;
    opt.dep_tol = dep_tol;
    opt.factors = opt.null_space = true;
    ImplicitResult lx = solve_implicit(A, b, opt);
    out.rank = lx.rank;
    if (lx.rank < m) return out;                 // a dependent row, compatible or not as an equation
    out.full_rank = true;
    out.vertex = std::move(lx.x);
    out.R = right_inverse_from_directions(A, lx.P);
    out.Z = std::move(lx.Z);
    return out;
}

// ---------------------------------------------------------------------------------------------
// The linear program   max c^T x   subject to  A x <= b   with m <= n and full rank (Theorem 3.10).
// ---------------------------------------------------------------------------------------------
struct ExplicitLpResult {
    enum class Status { Optimal, Unbounded, RankDeficient };
    Status status = Status::RankDeficient;
    ExplicitPolyhedron set;                  // the feasible set
    double value = 0;                        // optimal value  c^T x* = b^T u
    Vector u;                                // R^T c; the multipliers (c = A^T u, u >= 0) if Optimal
    std::vector<std::size_t> free_slacks;    // the i with u_i = 0: gamma_i >= 0 may be anything
    Vector ray;                              // if Unbounded: A ray <= 0 and c^T ray > 0

    // An optimal point: gamma has one entry (>= 0) for each index of free_slacks, q as in point().
    // Empty arguments give x*.  If m = n and no u_i is zero, x* is the only optimal point.
    Vector optimal_point(const Vector& gamma = {}, const Vector& q = {}) const {
        if (status != Status::Optimal) throw std::logic_error("absla::ExplicitLpResult: no optimal point");
        if (!gamma.empty() && gamma.size() != free_slacks.size())
            throw std::invalid_argument("absla::ExplicitLpResult::optimal_point: wrong size of gamma");
        Vector full(u.size(), 0.0);
        for (std::size_t t = 0; t < gamma.size(); ++t) full[free_slacks[t]] = gamma[t];
        return set.point(full, q);
    }
};

// zero_tol decides which numbers count as zero, relative to the size of the terms that are summed.
inline ExplicitLpResult solve_explicit_lp(const Vector& c, const Matrix& A, const Vector& b,
                                          double zero_tol = 1e-10, double dep_tol = 1e-10) {
    const std::size_t m = A.rows, n = A.cols;
    if (c.size() != n) throw std::invalid_argument("absla::solve_explicit_lp: size of c != cols of A");
    using Status = ExplicitLpResult::Status;
    ExplicitLpResult out;
    out.set = explicit_solution(A, b, dep_tol);
    if (!out.set.full_rank) return out;
    const Matrix &R = out.set.R, &Z = out.set.Z;

    // y = S^T c, with the entries that are only rounding error set to zero.
    auto reduce = [&](const Matrix& S) {
        Vector y(S.cols, 0.0), size(S.cols, 0.0);
        for (std::size_t j = 0; j < n; ++j)
            for (std::size_t t = 0; t < S.cols; ++t) {
                y[t] += S(j, t) * c[j];
                size[t] += std::fabs(S(j, t) * c[j]);
            }
        for (std::size_t t = 0; t < S.cols; ++t)
            if (std::fabs(y[t]) <= zero_tol * size[t]) y[t] = 0;
        return y;
    };

    out.u = reduce(R);
    const Vector h = reduce(Z);                              // the part of H c that can be nonzero
    if (std::any_of(h.begin(), h.end(), [](double v) { return v != 0; })) {
        out.status = Status::Unbounded;                      // case (a): along Z h, c^T ray = |h|^2
        out.ray = matvec(Z, h);
        return out;
    }
    const std::size_t worst = m ? static_cast<std::size_t>(std::min_element(out.u.begin(), out.u.end()) - out.u.begin()) : 0;
    if (m && out.u[worst] < 0) {
        out.status = Status::Unbounded;                      // case (b): along -R e_k, c^T ray = -u_k
        out.ray.resize(n);
        for (std::size_t j = 0; j < n; ++j) out.ray[j] = -R(j, worst);
        return out;
    }
    out.status = Status::Optimal;                            // case (c)
    out.value = dot(c, out.set.vertex);
    for (std::size_t i = 0; i < m; ++i)
        if (out.u[i] == 0) out.free_slacks.push_back(i);
    return out;
}

}  // namespace absla

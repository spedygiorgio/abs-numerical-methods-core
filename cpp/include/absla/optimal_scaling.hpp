// optimal_scaling.hpp - OPTIMALLY CONDITIONED choice of the scaling vectors v_i.
//
// =============================================================================================
// SOURCE
// =============================================================================================
//   [SY90] E. Spedicato, Z. Yang, "Optimally conditioned scaled ABS algorithms for linear systems",
//          J. Optim. Theory Appl. 67 (1990) 141-150.
//
// The article allows any nonsingular H_1 in the algorithm, but its proofs use H_i^2 = H_i, which needs
// H_1 = I.  Misprints and remarks on the text: docs/OPTIMAL_SCALING.md, section 1.
//
// =============================================================================================
// THE PROBLEM
// =============================================================================================
// After i steps the Abaffian depends on the parameters only through (H_1 = I, see core.hpp)
//        H_{i+1} = I - A^T V_i B_i^{-1} W_i^T,
//        B_i = W_i^T A^T V_i          the UPDATE MATRIX, i x i,
// where V_i = (v_1 .. v_i) are the scaling vectors and W_i = (w_1 .. w_i) the update parameters.
// B_i grows by one row and one column per step, so C_i = B_i^T B_i is a BORDERED symmetric positive
// definite matrix.  [SY90] chooses v_i so that cond(C_i) stays as small as possible.  For a bordered
// matrix
//        C' = [ C   d  ]      cond(C') <= max(lmax(C), mu) / min(lmin(C), mu) * (1 + f) / (1 - f),
//             [ d^T mu ]      f = sqrt(d^T C^{-1} d / mu) < 1            (bordered_condition_bound)
// and the last factor is smallest (= 1) when d = 0.
//
// =============================================================================================
// THE ANSWER OF THE PAPER, AND THE FORM USED HERE
// =============================================================================================
//   [SY90], m = n, A nonsingular:   v_i = A^{-T} H_i s     (s arbitrary),   w_i = H_i^T t,
//   with w_i^T H_i s = 1.  Used at every step it gives B_i = I, cond(B_i) = 1.  The projection of w_i
//   matters for B_i (without it B_i is only triangular), not for H_{i+1}.
//
// The formula contains A^{-T}.  It is not needed (derived here).  Write s = A^T v, i.e. start from
// ANY scaling vector v.  Since H_i = I - sum_{j<i} (A^T v_j) w_j^T when B_{i-1} = I,
//        A^{-T} H_i A^T v  =  v - sum_{j<i} (w_j^T A^T v) v_j ,
// a Gram-Schmidt step on v itself.  Only products with A^T appear, A may be rectangular (m <= n) or
// rank deficient, and the cost is one more vector of length m per step.
//
// =============================================================================================
// WHAT THE CHOICE REALLY DOES  (derived here, not stated in the paper)
// =============================================================================================
// (a) EVERY ABS METHOD WITH H_1 = I HAS AN OPTIMALLY CONDITIONED FORM WITH THE SAME ITERATES.  The
//     new v_i differs from the old one by a combination of the previous v_j, so V_i spans the same
//     space.  x_{i+1} (which solves V_i^T A x = V_i^T b along p_i) and H_{i+1} (which depends only
//     on the spans of A^T V_i and W_i) do not change.  In matrix terms, B = L U and the form
//     replaces V by V U^{-1} and W by W L^{-T}.
//     So the criterion selects how a method is WRITTEN, not which method is used.  In exact
//     arithmetic it cannot change x; it can only change the rounding errors.
//     The rounding errors do change.  Rounding leaves small violations tau_j != 0 of the equations
//     already processed.  The classic step length cancels the whole violation of equation i, also
//     the part sum_j c_j tau_j inherited from the old ones, and it does so along p_i, which is the
//     wrong direction for it.  The new v_i = v - sum_j c_j v_j subtracts that part.  This matters
//     for oblique methods (w_i far from s_i), where the plain form fails; for Huang and implicit LX
//     with their usual safeguards there is nothing left to gain.
// (b) IT IS CLOSELY RELATED TO REPROJECTION.  The new A^T v_i is H_i A^T v_i, therefore the step
//     computes H_i (H_i A^T v_i): the double product of modified Huang (for Huang's own parameters
//     [SY90] says so; here it holds for every method).
// (c) cond(B_i) = 1 DOES NOT IMPLY STABILITY.  H_{i+1} is an oblique projector whose norm can be
//     as large as one likes while B_i = I: the condition number of B_i does not see the angle
//     between s_i = H_i A^T v_i and w_i.  One step multiplies by I - s w^T / (w^T s), whose norm is
//     1 / cos(angle(s, w)) >= 1.  It is 1 only when w is parallel to s, which is the choice of
//     MINIMAL NORM of [SY90],  w_i = s_i / (s_i^T s_i).  Then H_{i+1} is an ORTHOGONAL projector.
//     `projector_norm` measures this second quantity.
//     In the experiments neither number predicts the error.  What goes wrong with oblique updates is
//     the size of the intermediate iterates (up to 1e17 times the solution, with ||H_i|| near 1).
//
// Results: docs/OPTIMAL_SCALING.md.
// =============================================================================================
#pragma once
#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "core.hpp"
#include "limited_memory.hpp"

namespace absla {

// How w_i is chosen.  Any admissible w_i gives cond(B_i) = 1, but see point (c) above.
enum class UpdateChoice {
    Given,        // the w_i of the method (Parameters::w, or z_i when that is empty)
    MinimalNorm   // w_i = s_i / (s_i^T s_i): H_i becomes an orthogonal projector.  z_i is NOT changed,
                  // and it must suit the new H_i: safe with z_i = s_i or a_i (then p_i = s_i, the
                  // optimally stable subclass); z_i = e_i can make p_i almost orthogonal to s_i
};

struct OptimalScalingOptions {
    double dep_tol = 1e-10;   // equation dependent when ||H_i A^T v|| <= dep_tol ||A^T v|| (auto_tol allowed)
    double res_tol = 1e-8;    // a dependent equation is compatible when its violation is below this
    // How many times the Gram-Schmidt step on v_i is made.  One is enough in exact arithmetic; in
    // floating point the second one keeps B_i = I when A is ill-conditioned ("twice is enough").
    int passes = 2;
    UpdateChoice update = UpdateChoice::Given;
    // true: the step length uses the violation of the ORIGINAL scaled equation, v^T (A x - b), with
    // everything else optimally conditioned.  Same number in exact arithmetic.  Only for experiments:
    // it shows that the gain in accuracy comes from the step length (point (a) above).
    bool original_violation = false;
};

struct OptimalScalingResult {
    Vector x;
    std::size_t rank = 0;
    std::vector<std::size_t> dependent_steps;   // redundant equations, skipped
    bool compatible = true;
    bool breakdown = false;
    std::size_t failed_step = 0;
    std::string message;

    std::vector<Vector> V;      // the optimally conditioned scaling vectors (length m)
    LowRankAbaffian H;          // H = I - sum s_j g_j^T with s_j = A^T v_j and g_j = w_j: the vectors
                                // H.S[j], H.G[j] are biorthogonal, H.G[i] . H.S[j] = (i == j)
};

// ---------------------------------------------------------------------------------------------
// solve_optimally_conditioned: runs the method described by `prm` (H_1 = I, any v, z, w) with its
// scaling vectors replaced by the optimally conditioned ones.  Same iterates as solve_generic in
// exact arithmetic.  Cost O((m + n) i) at step i plus one product A^T v; memory (m + 2 n) rank.
// ---------------------------------------------------------------------------------------------
inline OptimalScalingResult solve_optimally_conditioned(const Matrix& A, const Vector& b, const Parameters& prm,
                                                        OptimalScalingOptions opt = {}, Vector x0 = {},
                                                        std::size_t max_steps = 0) {
    const std::size_t m = A.rows, n = A.cols;
    opt.dep_tol = resolve_tol(opt.dep_tol, m, n);
    if (b.size() != m) throw std::invalid_argument("absla::solve_optimally_conditioned: size of b != rows of A");
    if (!prm.z) throw std::invalid_argument("absla::solve_optimally_conditioned: parameter z is required");
    if (prm.H1.rows != 0) throw std::invalid_argument("absla::solve_optimally_conditioned: needs H_1 = I");
    if (opt.passes < 1) throw std::invalid_argument("absla::solve_optimally_conditioned: passes must be >= 1");
    if (prm.on_start) prm.on_start();

    OptimalScalingResult res;
    res.H = LowRankAbaffian(n);
    res.x = x0.empty() ? Vector(n, 0.0) : std::move(x0);
    if (res.x.size() != n) throw std::invalid_argument("absla::solve_optimally_conditioned: size of x0 != cols of A");
    const std::size_t steps = max_steps ? max_steps : m;
    double largest_x = norm(res.x);              // see equation_holds
    const Matrix noH;                    // the Abaffian is not stored: parameters must not read State::H
    const Vector none;
    Vector r, v, u, s, p, z, w;
    std::vector<Vector>&S = res.H.S, &G = res.H.G;

    // y = H^T q, as many times as the scaling vectors are projected.
    auto HTmul = [&](const Vector& q) {
        Vector y = res.H.apply_transpose(q);
        for (int t = 1; t < opt.passes; ++t) y = res.H.apply_transpose(y);
        return y;
    };

    for (std::size_t step = 0; step < m && res.rank < steps; ++step) {
        if (prm.uses_residual) {
            r = matvec(A, res.x);
            for (std::size_t k = 0; k < m; ++k) r[k] -= b[k];
        }
        // ---- the scaling vector of the original method (some methods need p first) ---------------
        p.clear();
        auto state = [&](const Vector& s_now, const Vector& p_now) {
            return State{step, res.rank, A, b, noH, res.x, prm.uses_residual ? r : none, s_now, p_now};
        };
        if (prm.v_depends_on_p) {
            z = prm.z(state(none, none));
            p = HTmul(z);
            v = prm.v(state(none, p));
        } else {
            v = prm.v ? prm.v(state(none, none)) : unit(m, step);
        }
        if (v.size() != m) throw std::invalid_argument("absla::solve_optimally_conditioned: v must have size m");
        u = matTvec(A, v);
        const double tau0 = dot(u, res.x) - dot(v, b);     // violation of the original equation
        const double nu = norm(u);
        const double size_b = detail::rhs_size(v, b);         // of the original v, which changes below

        // ---- optimal conditioning: v <- v - sum_j (w_j^T A^T v) v_j,   s = A^T v ------------------
        s = u;
        for (int pass = 0; pass < opt.passes; ++pass)
            for (std::size_t j = 0; j < res.rank; ++j) {
                const double c = dot(G[j], s);
                if (c == 0.0) continue;
                for (std::size_t k = 0; k < n; ++k) s[k] -= c * S[j][k];
                for (std::size_t k = 0; k < m; ++k) v[k] -= c * res.V[j][k];
            }
        const double ns = norm(s);
        // Violation of the NEW scaled equation, v^T (A x - b) = s^T x - v^T b.
        const double tau = opt.original_violation ? tau0 : dot(s, res.x) - dot(v, b);
        if (res.rank == n || ns <= opt.dep_tol * std::max(nu, 1e-300)) {
            if (detail::equation_holds(tau0, size_b, nu, norm(res.x), opt.res_tol, largest_x)) {
                res.dependent_steps.push_back(step);
                continue;
            }
            res.compatible = false;
            res.failed_step = step;
            res.message = "incompatible system";
            break;
        }

        // ---- step along p = H^T z; the denominator v^T A p is s^T p for the new v -----------------
        if (!prm.v_depends_on_p) {
            z = prm.z(state(s, none));
            p = HTmul(z);
        }
        const double sp = dot(s, p);
        if (!detail::usable_denominator(sp, ns * norm(p))) {
            res.breakdown = true;
            res.failed_step = step;
            res.message = "condition v_i^T A p_i != 0 violated (bad choice of z_i)";
            break;
        }
        const double alpha = tau / sp;
        for (std::size_t c = 0; c < n; ++c) res.x[c] -= alpha * p[c];
        largest_x = std::max(largest_x, norm(res.x));

        // ---- update parameter w = H^T w0 / (w0^T s): then w^T s = 1 and w^T s_j = 0 for j < i ------
        if (opt.update == UpdateChoice::MinimalNorm) {
            w = s;
        } else {
            // The state holds the NEW x, as in solve_generic.
            w = HTmul(prm.w ? prm.w(state(s, p)) : z);
        }
        const double ws = dot(w, s);
        if (!detail::usable_denominator(ws, norm(w) * ns)) {
            res.breakdown = true;
            res.failed_step = step;
            res.message = "condition w_i^T H_i A^T v_i != 0 violated (bad choice of w_i)";
            break;
        }
        for (double& t : w) t /= ws;
        S.push_back(s);
        G.push_back(w);
        res.V.push_back(v);
        ++res.rank;
    }
    return res;
}

// =============================================================================================
// DIAGNOSTICS
// =============================================================================================

// Singular values of a small dense matrix, largest first (one-sided Jacobi: accurate, O(n^3) per
// sweep, no external library).
inline Vector singular_values(Matrix M) {
    if (M.rows > M.cols) M = transpose(M);     // work on the rows: they are contiguous in memory
    const std::size_t k = M.rows, n = M.cols;
    for (int sweep = 0; sweep < 60; ++sweep) {
        bool rotated = false;
        for (std::size_t i = 0; i + 1 < k; ++i)
            for (std::size_t j = i + 1; j < k; ++j) {
                double *a = M.row(i), *c = M.row(j);
                const double aa = dot(a, a, n), cc = dot(c, c, n), ac = dot(a, c, n);
                if (std::fabs(ac) <= 1e-15 * std::sqrt(aa) * std::sqrt(cc) || ac == 0.0) continue;
                rotated = true;
                const double th = (cc - aa) / (2.0 * ac);          // rotation that makes them orthogonal
                const double t = (th >= 0 ? 1.0 : -1.0) / (std::fabs(th) + std::hypot(1.0, th));
                const double co = 1.0 / std::hypot(1.0, t), si = co * t;
                for (std::size_t q = 0; q < n; ++q) {
                    const double x = a[q], y = c[q];
                    a[q] = co * x - si * y;
                    c[q] = si * x + co * y;
                }
            }
        if (!rotated) break;
    }
    Vector sv(k);
    for (std::size_t i = 0; i < k; ++i) sv[i] = norm(M.row(i), n);
    for (double t : sv)                        // NaN has no order, and std::sort could leave the array
        if (std::isnan(t)) return Vector(k, t);
    std::sort(sv.begin(), sv.end(), [](double a, double c) { return a > c; });
    return sv;
}

// cond(M) = largest / smallest singular value (infinity if the smallest is zero).
inline double condition_number(const Matrix& M) {
    const Vector sv = singular_values(M);
    if (sv.empty()) return 1.0;
    return sv.back() > 0.0 ? sv.front() / sv.back() : std::numeric_limits<double>::infinity();
}

// The update matrix B = W^T A^T V of [SY90], entry (i, j) = w_i . (A^T v_j).
inline Matrix update_matrix(const Matrix& A, const std::vector<Vector>& V, const std::vector<Vector>& W) {
    if (V.size() != W.size()) throw std::invalid_argument("absla::update_matrix: V and W must have the same number of vectors");
    Matrix B(W.size(), V.size());
    for (std::size_t j = 0; j < V.size(); ++j) {
        const Vector u = matTvec(A, V[j]);
        for (std::size_t i = 0; i < W.size(); ++i) B(i, j) = dot(W[i], u);
    }
    return B;
}

// The same method, which also writes in `W` every w_i it uses (solve_generic does not return them).
inline Parameters record_updates(Parameters prm, std::shared_ptr<std::vector<Vector>> W) {
    const ParamFn w = prm.w, z = prm.z;
    const std::function<void()> start = prm.on_start;
    auto last_z = std::make_shared<Vector>();
    prm.on_start = [W, start]() { W->clear(); if (start) start(); };
    prm.z = [z, last_z](const State& st) { return *last_z = z(st); };
    prm.w = [w, W, last_z](const State& st) {
        W->push_back(w ? w(st) : *last_z);      // an empty w means w_i = z_i
        return W->back();
    };
    return prm;
}

// ||H||_2 of an Abaffian: 1 for an orthogonal projector, larger for an oblique one (0 if H = 0).
inline double projector_norm(const LowRankAbaffian& H) {
    Matrix D(H.n, H.n);
    for (std::size_t k = 0; k < H.n; ++k) {
        const Vector row = H.apply_transpose(unit(H.n, k));     // row k of H
        std::copy(row.begin(), row.end(), D.row(k));
    }
    const Vector sv = singular_values(D);
    return sv.empty() ? 0.0 : sv.front();
}

// Spedicato's bound for cond([C d; d^T mu]) used by [SY90].  `lmin`, `lmax` are the extreme
// eigenvalues of C and `f2` = d^T C^{-1} d / mu, which is < 1 when the bordered matrix is positive
// definite.  (Proof: scale by diag(C, mu)^{1/2}; what remains has eigenvalues 1 and 1 +- sqrt(f2).)
inline double bordered_condition_bound(double lmin, double lmax, double mu, double f2) {
    if (!(lmin > 0) || !(mu > 0) || f2 < 0 || f2 >= 1)
        throw std::invalid_argument("absla::bordered_condition_bound: the matrix is not positive definite");
    const double f = std::sqrt(f2);
    return std::max(lmax, mu) / std::min(lmin, mu) * (1.0 + f) / (1.0 - f);
}

}  // namespace absla

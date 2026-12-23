// simplex_lx.hpp - the SIMPLEX METHOD for linear programming, built on the implicit LX algorithm.
//
//        minimise  c^T x     subject to   A x = b ,   0 <= x ,   x_j <= u_j  (u_j may be infinite)          (StandardLp)
//
// =============================================================================================
// THE METHOD  (Xia 1995; Zhang and Xia 1995; formulas from Spedicato, Xia, Bodon, Del Popolo, arXiv math/0105056, section 7)
// =============================================================================================
// The implicit LX algorithm takes z_i = w_i = e_k, with a different k at each step.  After the m equations the chosen k's are the BASIS B,
// and the Abaffian H gives the solutions of the system as  x + H^T q.  With H everything the simplex method needs is ready:
//        d = H^T e_N        the edge along which the nonbasic variable N grows         (classically: solve A_B d_B = -A_N)
//        r = H c            the reduced costs                                               (classically: solve A_B^T y = c_B)
//        H <- H - (H e_B - e_B) e_N^T H / (e_N^T H e_B)                              N enters the basis and B leaves it       (21)
// The last one costs m (n - m) multiplications.
//
// WHAT H IS.  With the columns ordered as (basic, nonbasic) the Abaffian of implicit LX is
//               H^T = [ 0   -T ]            T = A_B^{-1} A_N ,     m x (n - m) .
//                     [ 0    I ]
// T is the TABLEAU of the original simplex method of Dantzig, and (21) is its pivot.  So the ABS simplex method is the tableau method
// in condensed form: this is why A is not needed after the start, and why its accuracy must be watched (see below).
// What the ABS theory adds is the start: the m steps of implicit LX build T and a basic solution from any A, find the redundant
// equations, and need no artificial variables.  This file stores T, not H.
//
// COMPARED WITH THE REVISED SIMPLEX.  Per iteration, dense case:
//        tableau             m (n - m)                       update of T;  r is one more row
//        revised             m (n - m) + about 3 m^2          prices A_N^T y, solves with A_B and A_B^T, update of the factors
// The papers compare m (n - m) with 2 m^2 and conclude that the ABS form is better for m > n / 3; that count leaves out the computation of
// the reduced costs.  If all of them are computed the tableau always needs fewer operations on a DENSE A.  On a sparse one
// the revised method uses the zeros of A, while T fills up.  Measures in docs/SIMPLEX_LX.md.
//
// =============================================================================================
// WHAT IS OURS (the papers give the formulas above and no complete algorithm)
// =============================================================================================
// PHASE 1.  Basic variables may be out of their bounds.  The sum of the violations is minimised, starting from any basis: costs -1 for the basic
//   variables below 0, +1 for those above u.  The step goes on past the points where a variable becomes feasible,
//   as long as the sum decreases.
// UPPER BOUNDS.  A nonbasic variable is at 0 or at u_j; it can go from one to the other without a change of basis.
// CHOICE OF THE ENTERING VARIABLE.  Dantzig (largest |r_j|) or steepest edge (largest r_j^2 / ||H^T e_j||^2, the norms updated with the formulas of
//   Goldfarb and Reid 1977, which take one more product with T).
// CHOICE OF THE LEAVING VARIABLE.  Harris (1973): among those that would stop the step within the tolerance, the largest pivot.
// CYCLING.  After 50 steps without progress the smallest index rule of Bland (1977) is used until x moves.
// ACCURACY.  T is computed again from A, by implicit LX on the columns of the basis, when A x = b is no longer satisfied well or
//   every `refactor` iterations.  At the end x and the multipliers y are computed from A_B, and the answer is accepted only
//   if the three errors (A x = b with the bounds, signs of the reduced costs, gap) are small.
// SEQUENCES OF PROBLEMS.  SimplexLx keeps T.  After set_costs the primal method starts from the last basis; after set_rhs or set_bounds
//   the DUAL simplex method, with the same T.
// =============================================================================================
#pragma once
#include <chrono>
#include <limits>

#include "implicit_lx.hpp"
#include "level2.hpp"
#include "linear_programming.hpp"

namespace absla {

enum class SimplexPricing { Dantzig, SteepestEdge };

struct SimplexOptions {
    SimplexPricing pricing = SimplexPricing::SteepestEdge;
    double tol = 1e-9;                // on the bounds and on the reduced costs, for data scaled to size 1
    std::size_t max_iter = 0;         // 0 = 50 (m + n)
    std::size_t refactor = 500;       // T is computed again from A after this number of iterations
    bool scale = true;                // equilibrate the rows and columns of A first
};

struct SimplexResult : LpResult {     // status Optimal, Infeasible, Unbounded, or Stalled; the proofs are those of LpResult
    std::vector<std::size_t> basis;   // the basic variables
    std::vector<char> at_upper;       // for the others: 1 if at the upper bound
    std::size_t phase1 = 0;           // iterations before a feasible point was found
    std::size_t dual = 0;             // iterations of the dual simplex method
    std::size_t bland = 0;            // iterations with the rule against cycling
    std::size_t factorisations = 0;   // times T was computed from A
    double iteration_seconds = 0;     // time of the iterations alone, without start, new computations of T and final check
};

class SimplexLx {
public:
    explicit SimplexLx(StandardLp lp, SimplexOptions opt = {}) : lp_(std::move(lp)), opt_(opt), A_(lp_.A) {
        const std::size_t m = A_.rows, n = A_.cols;
        if (lp_.b.size() != m || lp_.c.size() != n || (!lp_.u.empty() && lp_.u.size() != n))
            throw std::invalid_argument("absla::SimplexLx: sizes of A, b, c, u do not match");
        if (lp_.u.empty()) lp_.u.assign(n, infinity);
        check_bounds();
        R_.assign(m, 1.0), S_.assign(n, 1.0);
        if (opt_.scale) detail::equilibrate(A_, R_, S_);
        scale_vectors();
        upper_.assign(n, 0);
    }

    void set_costs(const Vector& c) {
        if (c.size() != lp_.c.size()) throw std::invalid_argument("absla::SimplexLx::set_costs: wrong size");
        lp_.c = c;
        scale_vectors();
    }
    void set_rhs(const Vector& b) {
        if (b.size() != lp_.b.size()) throw std::invalid_argument("absla::SimplexLx::set_rhs: wrong size");
        lp_.b = b;
        scale_vectors();
        moved_ = true;
    }
    void set_bounds(const Vector& u) {
        if (u.size() != lp_.u.size()) throw std::invalid_argument("absla::SimplexLx::set_bounds: wrong size");
        lp_.u = u;
        check_bounds();
        scale_vectors();
        moved_ = true;
    }
    // Start from this basis (for instance that of another problem).  Columns that depend on the others are replaced.
    void set_basis(const std::vector<std::size_t>& basis, const std::vector<char>& at_upper = {}) {
        const std::size_t n = A_.cols;
        std::vector<char> in(n, 0);
        for (std::size_t j : basis) {
            if (j >= n) throw std::invalid_argument("absla::SimplexLx::set_basis: index out of range");
            in[j] = 1;
        }
        upper_.assign(n, 0);
        if (!at_upper.empty()) {
            if (at_upper.size() != n) throw std::invalid_argument("absla::SimplexLx::set_basis: wrong size");
            for (std::size_t j = 0; j < n; ++j) upper_[j] = at_upper[j] && !in[j] && std::isfinite(u_[j]);
        }
        wanted_ = std::move(in);
        ready_ = false;
    }

    SimplexResult solve();

    // The Abaffian of implicit LX for the present basis (of the scaled matrix R A S), written out from T.  For tests and for study.
    Matrix abaffian() const {
        Matrix H(A_.cols, A_.cols);
        for (std::size_t q = 0; q < nonbasic_.size(); ++q) {
            H(nonbasic_[q], nonbasic_[q]) = 1;
            for (std::size_t i = 0; i < basic_.size(); ++i) H(nonbasic_[q], basic_[i]) = -T_(i, q);
        }
        return H;
    }

private:
    static constexpr double infinity = std::numeric_limits<double>::infinity();
    StandardLp lp_;                    // the problem as given
    SimplexOptions opt_;
    Matrix A_;                         // scaled:  R A S
    Vector R_, S_, b_, c_, u_;
    double beta_ = 1, gamma_ = 1;      // sizes of b and c
    // ---- state ----
    bool ready_ = false;               // T belongs to the present basis
    bool moved_ = false;               // b or u changed: x must be computed again
    bool have_basis_ = false;
    Matrix T_;                         // rank x n storage; row i belongs to basic_[i], column q < nonbasic_.size() to nonbasic_[q]
    std::vector<std::size_t> basic_, nonbasic_, rows_;    // rows_: the independent equations
    std::vector<char> upper_, wanted_;
    Vector xb_, r_, weight_;           // basic variables, reduced costs, squared lengths of the edges

    void check_bounds() const {
        for (double v : lp_.u)
            if (!(v >= 0)) throw std::invalid_argument("absla::SimplexLx: upper bounds must not be negative");
    }
    void scale_vectors() {
        const std::size_t m = A_.rows, n = A_.cols;
        b_ = lp_.b, c_ = lp_.c, u_ = lp_.u;
        for (std::size_t i = 0; i < m; ++i) b_[i] *= R_[i];
        for (std::size_t j = 0; j < n; ++j) c_[j] *= S_[j], u_[j] /= S_[j];
        // The tolerances are absolute: b, u and c are divided by their sizes.  If b = 0 only the bounds have a size.
        beta_ = detail::max_entry(b_);
        if (beta_ == 0) {
            Vector finite;
            for (double v : u_) if (std::isfinite(v) && v > 0) finite.push_back(v);
            std::sort(finite.begin(), finite.end());
            beta_ = finite.empty() ? 1.0 : finite[finite.size() / 2];
        }
        gamma_ = detail::max_entry(c_);
        if (gamma_ == 0) gamma_ = 1;
        for (double& v : b_) v /= beta_;
        for (double& v : u_) v /= beta_;
        for (double& v : c_) v /= gamma_;
    }
    double value(std::size_t j) const { return upper_[j] ? u_[j] : 0.0; }       // of a nonbasic variable

    // IMPLICIT LX.  Step i: s = H a_i (s_j = 0 on the basis), k = the largest |s_k|, then the update of T and x.  Variables of `wanted_` are taken
    // first.  False if an equation contradicts the others.
    bool factorise() {
        const std::size_t m = A_.rows, n = A_.cols;
        T_ = Matrix(std::min(m, n), n);
        basic_.clear(), rows_.clear(), xb_.clear();
        nonbasic_.resize(n);
        for (std::size_t j = 0; j < n; ++j) nonbasic_[j] = j;
        if (wanted_.empty()) wanted_.assign(n, 0);
        else for (std::size_t j = 0; j < n; ++j) if (wanted_[j]) upper_[j] = 0;
        Vector s(n), ab(m), column(m);
        bool compatible = true;
        for (std::size_t i = 0; i < m; ++i) {
            const std::size_t rank = basic_.size(), free = nonbasic_.size();
            const double* a = A_.row(i);
            double size = 0, tau = b_[i], longest = 0;                // longest: the largest |x_j|, it gives the rounding errors of tau
            for (std::size_t j = 0; j < n; ++j) size = std::max(size, std::fabs(a[j]));
            for (std::size_t q = 0; q < free; ++q) {
                const std::size_t j = nonbasic_[q];
                s[q] = a[j];
                if (upper_[j] && !wanted_[j]) tau -= a[j] * u_[j], longest = std::max(longest, u_[j]);
            }
            for (std::size_t l = 0; l < rank; ++l) {
                ab[l] = a[basic_[l]];
                tau -= ab[l] * xb_[l], longest = std::max(longest, std::fabs(xb_[l]));
            }
            if (rank) detail::add_product_T(-1.0, T_.row(0), rank, free, n, ab.data(), s.data());
            std::size_t best = free, second = free;
            for (std::size_t q = 0; q < free; ++q) {
                std::size_t& t = wanted_[nonbasic_[q]] ? best : second;
                if (t == free || std::fabs(s[q]) > std::fabs(s[t])) t = q;
            }
            if (best == free || std::fabs(s[best]) <= 1e-9 * size) best = second;
            if (best == free || std::fabs(s[best]) <= 1e-9 * size) {                  // a combination of the previous equations
                if (std::fabs(tau) > 1e-9 * (std::fabs(b_[i]) + size * longest)) compatible = false;
                continue;
            }
            // k enters: row for k, then the others.  Column `best` of T is replaced by the last one.
            const std::size_t k = nonbasic_[best];
            const double pivot = s[best];
            for (std::size_t l = 0; l < rank; ++l) column[l] = T_(l, best);
            if (upper_[k]) tau += a[k] * u_[k];                                        // no longer at its bound
            const double theta = tau / pivot;
            if (upper_[k]) for (std::size_t l = 0; l < rank; ++l) xb_[l] += column[l] * u_[k];
            upper_[k] = 0;
            const std::size_t last = free - 1;
            for (std::size_t l = 0; l < rank; ++l) T_(l, best) = T_(l, last), xb_[l] -= theta * column[l];
            s[best] = s[last];
            nonbasic_[best] = nonbasic_[last];
            nonbasic_.pop_back();
            double* t = T_.row(rank);
            for (std::size_t q = 0; q < last; ++q) t[q] = s[q] / pivot;
            if (rank && last) detail::add_outer(-1.0, column.data(), t, T_.row(0), rank, last, n);
            basic_.push_back(k), rows_.push_back(i), xb_.push_back(theta);
        }
        for (std::size_t j = 0; j < n; ++j) if (wanted_[j]) wanted_[j] = 0;
        ready_ = have_basis_ = true;
        moved_ = false;
        weight_.clear();
        return compatible;
    }
    void remember_basis() {
        wanted_.assign(A_.cols, 0);
        for (std::size_t j : basic_) wanted_[j] = 1;
    }
    // v -> A_B^{-1} v  or  A_B^{-T} v, by implicit LX on the square matrix.
    Vector solve_basis(const Vector& v, bool transposed) const {
        const std::size_t k = basic_.size();
        Matrix B(k, k);
        for (std::size_t i = 0; i < k; ++i)
            for (std::size_t l = 0; l < k; ++l) (transposed ? B(l, i) : B(i, l)) = A_(rows_[i], basic_[l]);
        return k ? solve_lx(B, v).x : Vector();
    }
    Vector right_side() const {        // b - A_N x_N on the independent equations
        Vector v(rows_.size());
        for (std::size_t i = 0; i < rows_.size(); ++i) {
            v[i] = b_[rows_[i]];
            for (std::size_t j : nonbasic_) if (upper_[j]) v[i] -= A_(rows_[i], j) * u_[j];
        }
        return v;
    }
    Vector full_x() const {
        Vector x(A_.cols);
        for (std::size_t j : nonbasic_) x[j] = value(j);
        for (std::size_t i = 0; i < basic_.size(); ++i) x[basic_[i]] = xb_[i];
        return x;
    }
    double equations_error() const {   // relative to the terms of the sums
        const Vector x = full_x();
        double worst = 0;
        for (std::size_t i : rows_) {
            double t = -b_[i], size = std::fabs(b_[i]);
            for (std::size_t j = 0; j < A_.cols; ++j) t += A_(i, j) * x[j], size += std::fabs(A_(i, j) * x[j]);
            worst = std::max(worst, std::fabs(t) / std::max(size, 1.0));
        }
        return worst;
    }
    // r = H g for costs g given on the basis; with `costs` also those of the nonbasic variables.
    void reduced(const Vector& g_basic, bool costs, Vector& r) const {
        const std::size_t free = nonbasic_.size();
        r.assign(free, 0.0);
        if (costs) for (std::size_t q = 0; q < free; ++q) r[q] = c_[nonbasic_[q]];
        if (!basic_.empty() && free) detail::add_product_T(-1.0, T_.row(0), basic_.size(), free, T_.cols, g_basic.data(), r.data());
    }
    Vector basic_costs() const {
        Vector g(basic_.size());
        for (std::size_t i = 0; i < g.size(); ++i) g[i] = c_[basic_[i]];
        return g;
    }
    void compute_weights() {
        weight_.assign(nonbasic_.size(), 1.0);
        for (std::size_t i = 0; i < basic_.size(); ++i)
            for (std::size_t q = 0; q < weight_.size(); ++q) weight_[q] += T_(i, q) * T_(i, q);
    }
    // Formula (21): nonbasic_[q] enters, basic_[p] leaves.  `row` receives the new row p of T.
    void pivot(std::size_t p, std::size_t q, Vector& column, Vector& row) {
        const std::size_t rank = basic_.size(), free = nonbasic_.size();
        const double t = T_(p, q);
        row.assign(T_.row(p), T_.row(p) + free);
        for (double& v : row) v /= t;
        if (!weight_.empty()) {                                   // Goldfarb and Reid
            Vector tau(free, 0.0);
            detail::add_product_T(1.0, T_.row(0), rank, free, T_.cols, column.data(), tau.data());
            const double wq = weight_[q];
            for (std::size_t j = 0; j < free; ++j)
                weight_[j] = std::max(weight_[j] - 2 * row[j] * tau[j] + row[j] * row[j] * wq, 1 + row[j] * row[j]);
            weight_[q] = std::max(wq / (t * t), 1.0);
        }
        row[q] = 1 / t;
        const double kept = column[p];
        for (std::size_t i = 0; i < rank; ++i) T_(i, q) = 0;
        column[p] = 0;
        detail::add_outer(-1.0, column.data(), row.data(), T_.row(0), rank, free, T_.cols);
        column[p] = kept;
        std::copy(row.begin(), row.end(), T_.row(p));
        std::swap(basic_[p], nonbasic_[q]);
    }

    enum class Outcome { Done, NoSolution, Limit, Refactor };
    Outcome primal(SimplexResult& res, std::size_t limit, bool& phase1, Vector& ray);
    Outcome dual(SimplexResult& res, std::size_t limit);
    bool finish(SimplexResult& res, bool phase1, const Vector& ray, double tolerance);
};

// The primal method, both phases.  Done = optimal; NoSolution = infeasible (phase1 true) or unbounded, with the edge in `ray`.
inline SimplexLx::Outcome SimplexLx::primal(SimplexResult& res, std::size_t limit, bool& phase1, Vector& ray) {
    const double tol = opt_.tol;
    const std::size_t rank = basic_.size(), free = nonbasic_.size();
    struct Stop { double t; std::size_t i; double slope; bool hard, to_upper; };
    std::vector<Stop> stops;
    Vector column(rank), row, g(rank);
    bool costs_ready = false;
    std::size_t still = 0, since = 0;
    if (opt_.pricing == SimplexPricing::SteepestEdge && weight_.empty()) compute_weights();
    if (opt_.pricing == SimplexPricing::Dantzig) weight_.clear();
    for (;; ++since) {
        // ---- reduced costs: of the violations, or of c -----------------------------------------------------
        phase1 = false;
        for (std::size_t i = 0; i < rank; ++i) {
            g[i] = xb_[i] < -tol ? -1.0 : xb_[i] > u_[basic_[i]] + tol ? 1.0 : 0.0;
            phase1 = phase1 || g[i] != 0;
        }
        if (phase1) reduced(g, false, r_), costs_ready = false;
        else if (!costs_ready) reduced(basic_costs(), true, r_), costs_ready = true;
        if (since == opt_.refactor) return Outcome::Refactor;
        // ---- the entering variable ---------------------------------------------------------------------------
        const bool bland = still > 50;
        std::size_t q = free;
        double best = 0;
        for (std::size_t j = 0; j < free; ++j) {
            const std::size_t k = nonbasic_[j];
            if (!(upper_[k] ? r_[j] > tol : r_[j] < -tol) || u_[k] == 0) continue;
            if (bland) {
                if (q == free || k < nonbasic_[q]) q = j;
                continue;
            }
            const double merit = weight_.empty() ? std::fabs(r_[j]) : r_[j] * r_[j] / weight_[j];
            if (merit > best) best = merit, q = j;
        }
        if (q == free) {
            if (phase1) return Outcome::NoSolution;
            // A reduced cost below tol may still be a true one, if the costs that make it are very different in size.  Last look with
            // r computed again and compared with the terms of its own sum.
            if (still > 50) return Outcome::Done;
            reduced(basic_costs(), true, r_);
            Vector size(free);
            for (std::size_t j = 0; j < free; ++j) size[j] = std::fabs(c_[nonbasic_[j]]);
            for (std::size_t i = 0; i < rank; ++i)
                if (const double f = std::fabs(c_[basic_[i]]); f > 0)
                    for (std::size_t j = 0; j < free; ++j) size[j] += f * std::fabs(T_(i, j));
            best = 1e-9;
            for (std::size_t j = 0; j < free; ++j) {
                const std::size_t k = nonbasic_[j];
                const double wrong = upper_[k] ? r_[j] : -r_[j];
                if (u_[k] != 0 && wrong > best * size[j]) best = wrong / size[j], q = j;
            }
            if (q == free) return Outcome::Done;
        }
        if (res.iterations >= int(limit)) return Outcome::Limit;
        const std::size_t k = nonbasic_[q];
        const double sign = upper_[k] ? -1.0 : 1.0;                         // x_k grows or decreases
        for (std::size_t i = 0; i < rank; ++i) column[i] = T_(i, q);
        // ---- the leaving variable.  Basic variable i moves by  t * slope ------------------------------------------
        double largest = 0;
        for (double v : column) largest = std::max(largest, std::fabs(v));
        const double tiny = 1e-9 * std::max(largest, 1.0);
        stops.clear();
        double limit_t = u_[k];                                              // the bound of x_k itself
        for (std::size_t i = 0; i < rank; ++i) {
            const double slope = -sign * column[i], x = xb_[i], up = u_[basic_[i]];
            if (!(std::fabs(slope) > tiny) || std::isinf(slope)) continue;         // no NaN below: std::sort needs an order
            if (slope < 0) {
                if (x > up + tol) stops.push_back({(up - x) / slope, i, -slope, false, true});
                if (x >= -tol) stops.push_back({std::max(x, 0.0) / -slope, i, -slope, x <= up + tol, false});
            } else {
                if (x < -tol) stops.push_back({-x / slope, i, slope, false, false});
                if (std::isfinite(up) && x <= up + tol) stops.push_back({std::max(up - x, 0.0) / slope, i, slope, x >= -tol, true});
            }
        }
        const Stop* chosen = nullptr;
        if (!phase1) {
            double reach = infinity;                                         // Harris: how far with the bounds relaxed by tol
            for (const Stop& s : stops) reach = std::min(reach, s.t + (bland ? 0.0 : tol / s.slope));
            for (const Stop& s : stops) {
                if (s.t > reach) continue;
                if (!chosen || (bland ? basic_[s.i] < basic_[chosen->i] : s.slope > chosen->slope)) chosen = &s;
            }
        } else {
            // The sum of the violations falls with slope -|r_q|; at each stop the slope grows by the speed of that variable.
            std::sort(stops.begin(), stops.end(), [&](const Stop& a, const Stop& b) {
                return a.t != b.t ? a.t < b.t : basic_[a.i] < basic_[b.i];
            });
            double slope = -std::fabs(r_[q]);
            for (const Stop& s : stops) {
                if (s.t > limit_t) break;
                slope += s.slope;
                if (bland && s.hard) {                                       // smallest index among the equal ones: the first
                    chosen = &s;
                    break;
                }
                // The best pivot met so far, unless the present one is good: stopping earlier is always allowed.
                if (!chosen || s.slope >= 0.1 * largest || s.slope >= chosen->slope) chosen = &s;
                if (slope >= 0) break;
            }
        }
        // ---- the step --------------------------------------------------------------------------------------------
        ++res.iterations;
        res.phase1 += phase1;
        res.bland += bland;
        if (!chosen || chosen->t >= limit_t) {
            if (!std::isfinite(limit_t)) {
                if (phase1) return Outcome::Refactor;                        // impossible in exact arithmetic
                ray.assign(A_.cols, 0.0);
                ray[k] = sign;
                for (std::size_t i = 0; i < rank; ++i) if (std::fabs(column[i]) > tiny) ray[basic_[i]] = -sign * column[i];
                return Outcome::NoSolution;
            }
            for (std::size_t i = 0; i < rank; ++i) xb_[i] -= sign * limit_t * column[i];
            upper_[k] = !upper_[k];
            still = limit_t > 1e-12 ? 0 : still + 1;
            continue;
        }
        const Stop s = *chosen;
        if (std::fabs(column[s.i]) < 1e-7 && since > 0) return Outcome::Refactor;       // too small a pivot for an old T
        const double start = value(k);
        const std::size_t leaving = basic_[s.i];
        for (std::size_t i = 0; i < rank; ++i) xb_[i] -= sign * s.t * column[i];
        xb_[s.i] = start + sign * s.t;
        upper_[k] = 0;
        upper_[leaving] = s.to_upper;
        const double rq = r_[q];
        pivot(s.i, q, column, row);
        if (costs_ready) {                                                    // r is one more row of the tableau
            for (std::size_t j = 0; j < free; ++j) r_[j] -= rq * row[j];
            r_[q] = -rq * row[q];
        }
        still = s.t > 1e-12 ? 0 : still + 1;
    }
}

// The dual method: the reduced costs have the right signs and stay so, while basic variables out of their bounds leave one at a time.
// Outcome::Done = feasible, hence optimal.  Anything else: the primal method takes over from the present basis.
inline SimplexLx::Outcome SimplexLx::dual(SimplexResult& res, std::size_t limit) {
    const double tol = opt_.tol;
    const std::size_t rank = basic_.size(), free = nonbasic_.size();
    reduced(basic_costs(), true, r_);
    for (std::size_t j = 0; j < free; ++j) {
        const std::size_t k = nonbasic_[j];
        if (u_[k] == 0 || !(upper_[k] ? r_[j] > tol : r_[j] < -tol)) continue;
        if (!std::isfinite(u_[k])) return Outcome::Limit;                     // not a basis for this method
        // Wrong sign, but the variable has two bounds: on the other one the sign is right.
        const double step = upper_[k] ? -u_[k] : u_[k];
        for (std::size_t i = 0; i < rank; ++i) xb_[i] -= step * T_(i, j);
        upper_[k] = !upper_[k];
    }
    weight_.clear();                                                           // not updated here: the primal method computes them again
    Vector column(rank), row;
    const std::size_t most = 5 * (rank + 10);
    for (std::size_t it = 0; it < most && it < opt_.refactor; ++it) {
        std::size_t p = rank;
        double worst = tol;
        for (std::size_t i = 0; i < rank; ++i) {
            const double v = std::max(-xb_[i], xb_[i] - u_[basic_[i]]);
            if (v > worst) worst = v, p = i;
        }
        if (p == rank) return Outcome::Done;
        if (res.iterations >= int(limit)) return Outcome::Limit;
        const bool below = xb_[p] < 0;
        // x_p must move towards its bound:  dx_p = -T_pq dx_q.
        const double* t = T_.row(p);
        double reach = infinity;
        const auto useful = [&](std::size_t j) {
            const std::size_t k = nonbasic_[j];
            if (u_[k] == 0) return false;
            const double s = (upper_[k] ? 1.0 : -1.0) * t[j] * (below ? 1.0 : -1.0);     // speed of x_p in the right direction
            return s > 1e-9;
        };
        for (std::size_t j = 0; j < free; ++j) if (useful(j)) reach = std::min(reach, (std::fabs(r_[j]) + tol) / std::fabs(t[j]));
        std::size_t q = free;
        for (std::size_t j = 0; j < free; ++j)
            if (useful(j) && std::fabs(r_[j]) / std::fabs(t[j]) <= reach && (q == free || std::fabs(t[j]) > std::fabs(t[q]))) q = j;
        if (q == free || std::fabs(t[q]) < 1e-7) return Outcome::NoSolution;             // phase 1 will prove it
        const std::size_t k = nonbasic_[q], leaving = basic_[p];
        const double bound = below ? 0.0 : u_[leaving], step = (xb_[p] - bound) / t[q];
        for (std::size_t i = 0; i < rank; ++i) column[i] = T_(i, q);
        for (std::size_t i = 0; i < rank; ++i) xb_[i] -= step * column[i];
        xb_[p] = value(k) + step;
        upper_[k] = 0;
        upper_[leaving] = !below;
        const double rq = r_[q];
        pivot(p, q, column, row);
        for (std::size_t j = 0; j < free; ++j) r_[j] -= rq * row[j];
        r_[q] = -rq * row[q];
        ++res.iterations, ++res.dual;
    }
    return Outcome::Limit;
}

// Compute x and y from A_B, check the answer on the scaled data and, if it is good, write it in `res` in the original units.
inline bool SimplexLx::finish(SimplexResult& res, bool phase1, const Vector& ray, double tolerance) {
    const std::size_t m = A_.rows, n = A_.cols, rank = basic_.size();
    xb_ = solve_basis(right_side(), false);
    if (xb_.size() != rank) return false;
    Vector x = full_x();
    Vector g(rank);
    for (std::size_t i = 0; i < rank; ++i)
        g[i] = !phase1 ? c_[basic_[i]] : xb_[i] < -opt_.tol ? -1.0 : xb_[i] > u_[basic_[i]] + opt_.tol ? 1.0 : 0.0;
    const Vector yb = solve_basis(g, true);
    if (yb.size() != rank) return false;
    Vector y(m, 0.0);
    for (std::size_t i = 0; i < rank; ++i) y[rows_[i]] = yb[i];
    const Vector Aty = matTvec(A_, y);
    double by = 0;
    for (std::size_t i = 0; i < m; ++i) by += b_[i] * y[i];

    if (phase1) {
        // g = A^T y must be <= 0 where there is no upper bound, and then b^T y - sum u_j max(g_j, 0) > 0 is a proof.
        const double size = detail::max_entry(y);
        double sum = by, terms = std::fabs(by);
        for (std::size_t j = 0; j < n; ++j) {
            double a = 0;
            for (std::size_t i = 0; i < m; ++i) a = std::max(a, std::fabs(A_(i, j)));
            if (std::isfinite(u_[j])) sum -= u_[j] * std::max(Aty[j], 0.0), terms += u_[j] * std::max(Aty[j], 0.0);
            else if (Aty[j] > 1e-9 * a * size) return false;
        }
        if (!(sum > 1e-9 * terms)) return false;
        res.status = LpStatus::Infeasible;
        res.objective = infinity;
        res.y = y;
        for (std::size_t i = 0; i < m; ++i) res.y[i] *= R_[i] / (sum * beta_);
        return true;
    }
    // ---- errors -------------------------------------------------------------------------------------------------
    double outside = 0, xsize = 1, wrong = 0, cx = 0, dual_value = by, csize = 1;
    for (std::size_t j = 0; j < n; ++j) {
        outside = std::max(outside, std::max(-x[j], x[j] - u_[j]));
        xsize = std::max(xsize, std::fabs(x[j]));
        x[j] = std::min(std::max(x[j], 0.0), u_[j]);
        cx += c_[j] * x[j];
        const double r = c_[j] - Aty[j];
        csize = std::max(csize, std::fabs(Aty[j]));
        if (r < 0 && std::isfinite(u_[j])) dual_value += u_[j] * r;
        else wrong = std::max(wrong, -r);
    }
    double equations = 0;
    for (std::size_t i = 0; i < m; ++i) {
        double t = -b_[i], size = 1;
        for (std::size_t j = 0; j < n; ++j) t += A_(i, j) * x[j], size = std::max(size, std::fabs(A_(i, j) * x[j]));
        equations = std::max(equations, std::fabs(t) / size);
    }
    res.primal_error = std::max(outside / xsize, equations);
    res.x = x;
    for (std::size_t j = 0; j < n; ++j) res.x[j] = x[j] == u_[j] ? lp_.u[j] : std::min(x[j] * S_[j] * beta_, lp_.u[j]);
    if (!ray.empty()) {
        double slope = 0, longest = detail::max_entry(ray);
        for (std::size_t j = 0; j < n; ++j) slope += c_[j] * ray[j];
        if (!(slope < 0) || res.primal_error > tolerance) return false;
        res.ray.assign(n, 0.0);
        for (std::size_t j = 0; j < n; ++j) {
            if (ray[j] < -1e-9 * longest || (ray[j] > 1e-9 * longest && std::isfinite(u_[j]))) return false;
            if (!std::isfinite(u_[j])) res.ray[j] = std::max(ray[j], 0.0);
        }
        for (std::size_t i = 0; i < m; ++i) {
            double sum = 0, size = 0;
            for (std::size_t j = 0; j < n; ++j) sum += A_(i, j) * res.ray[j], size = std::max(size, std::fabs(A_(i, j)) * longest);
            if (std::fabs(sum) > 1e-9 * size) return false;
        }
        double original = 0;
        for (std::size_t j = 0; j < n; ++j) res.ray[j] *= S_[j], original += lp_.c[j] * res.ray[j];
        if (!(original < 0)) return false;
        for (double& v : res.ray) v /= -original;
        res.status = LpStatus::Unbounded;
        res.objective = -infinity;
        return true;
    }
    res.dual_error = wrong / csize;
    res.gap = std::fabs(cx - dual_value) / (1 + std::fabs(cx));
    res.y = y;
    for (std::size_t i = 0; i < m; ++i) res.y[i] *= R_[i] * gamma_;
    res.objective = lp_.offset + dot(lp_.c, res.x);
    if (!(res.error() <= tolerance)) return false;
    res.status = LpStatus::Optimal;
    return true;
}

inline SimplexResult SimplexLx::solve() {
    SimplexResult res;
    const std::size_t limit = opt_.max_iter ? opt_.max_iter : 50 * (A_.rows + A_.cols);
    const bool warm = have_basis_;
    if (!ready_) {
        ++res.factorisations;
        if (!factorise()) {                                    // an equation contradicts the others
            LpResult proof;
            detail::diagnose_lp(A_, b_, c_, u_, proof);
            ready_ = false;
            if (proof.status != LpStatus::Infeasible) return res;
            res.status = proof.status;
            res.objective = infinity;
            res.y = proof.y;
            for (std::size_t i = 0; i < A_.rows; ++i) res.y[i] *= R_[i] / beta_;
            return res;
        }
    } else if (moved_) {
        for (std::size_t j : nonbasic_) if (!std::isfinite(u_[j])) upper_[j] = 0;
        // The equations left out because they depend on the others may contradict them with the new b.
        const Vector x = solve_basis(right_side(), false);
        if (x.size() == basic_.size()) xb_ = x;
        moved_ = false;
        if (rows_.size() < A_.rows) {
            const Vector y = full_x();
            const double longest = detail::max_entry(y);
            for (std::size_t i = 0; i < A_.rows; ++i) {
                double t = -b_[i], size = 0;
                for (std::size_t j = 0; j < A_.cols; ++j) t += A_(i, j) * y[j], size = std::max(size, std::fabs(A_(i, j)));
                if (std::fabs(t) > 1e-9 * (std::fabs(b_[i]) + size * longest)) {
                    remember_basis();
                    ready_ = false;
                    return solve();
                }
            }
        }
    }
    bool try_dual = warm;
    for (int round = 0; round < 40; ++round) {
        bool phase1 = false;
        Vector ray;
        const auto t0 = std::chrono::steady_clock::now();
        if (try_dual) dual(res, limit);
        try_dual = false;
        const Outcome o = primal(res, limit, phase1, ray);
        res.iteration_seconds += std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        if (o == Outcome::Limit) break;
        if (o != Outcome::Refactor) {
            const Vector before = xb_;
            if (equations_error() < 1e-7 && finish(res, phase1, ray, 1e-8)) break;
            xb_ = before;
        }
        // T has lost accuracy, or it is old: once more from A.
        remember_basis();
        ++res.factorisations;
        factorise();
    }
    res.basis = basic_;
    std::sort(res.basis.begin(), res.basis.end());
    res.at_upper = upper_;
    return res;
}

inline SimplexResult solve_simplex(const StandardLp& lp, const SimplexOptions& opt = {}) { return SimplexLx(lp, opt).solve(); }

}  // namespace absla

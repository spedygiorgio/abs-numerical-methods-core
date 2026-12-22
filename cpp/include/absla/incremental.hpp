// incremental.hpp - STREAMING implicit LX: add equations one at a time.
//
// WHY THIS IS A NATURAL FIT FOR ABS
//   An ABS step looks at ONE equation at a time and updates the current solution x and the
//   current Abaffian H (stored compactly, see implicit_lx.hpp).  Nothing in the method needs the
//   whole matrix up front.  So after solving k equations we can accept equation k+1 at the cost
//   of ONE step, O(n * k) operations, whereas LU / QR based solvers must refactor (O(n k^2)) or
//   use special update formulas.  At every moment x satisfies ALL equations added so far (a
//   "basic" solution when k < n), and every other solution is x + Z q with Z the null-space basis.
//
//   Typical uses: online data (a new measurement = a new equation), adding constraints to a QP
//   one by one, active-set methods where constraints enter the working set.
//
// REMOVING AN EQUATION
//   Active-set methods also need the opposite operation.  Write A = [ B | N ], B the pivot columns.
//   What this class stores is a table that gives the pivot unknowns from the free ones:
//          x_B = B^{-1} y  +  C^T x_N            (y = the values of the equations, C^T = -B^{-1} N)
//   An ABS step EXCHANGES the value y_i of the new equation with the pivot unknown x_k.  Removing
//   equation i is the opposite exchange: y_i leaves the table and one unknown x_q becomes free again.
//   The pivot is the entry of column i of B^{-1}, so B^{-1} must be stored too (k x k numbers).  It
//   is the inverse built by the ABS steps, B^{-1} = P L^{-1}.  We choose the q with the largest pivot,
//   so that no multiplier exceeds 1.  Cost O(n k), against O(n k^2) for starting again.
//   To use it, construct with  removable = true  (about k^2 more numbers and operations per step).
//   Xia, Liu and Zhang (1993) treat the removal for other forms of the Abaffian; the formulas for
//   this compact form are derived here.
//
// USAGE
//   IncrementalLX s(n);
//   auto status = s.add_equation(a, b);      // a points to n doubles
//   s.x(); s.rank(); s.null_space();
//   IncrementalLX t(n, 1e-10, 1e-8, true);   // true = removable
//   t.remove_equation(2);                    // the third of the equations accepted so far
#pragma once
#include "implicit_lx.hpp"

namespace absla {

class IncrementalLX {
public:
    enum class Status { Added, Redundant, Incompatible };

    explicit IncrementalLX(std::size_t n, double dep_tol = 1e-10, double res_tol = 1e-8,
                           bool removable = false)
        : n_(n), dep_tol_(resolve_tol(dep_tol, n, n)), res_tol_(res_tol), removable_(removable), C_(n, n),
          x_(n, 0.0), s_(n, 0.0), pk_(n, 0.0) {
        if (removable_) Binv_ = Matrix(n, n);
        for (std::size_t j = 0; j < n; ++j) free_.push_back(j);
    }

    // Process the equation  a^T x = b.  Same formulas as one step of solve_implicit (Pivoting::Column).
    Status add_equation(const double* a, double b) {
        const std::size_t T = piv_.size();
        const double na = norm(a, n_);
        // s = H a on the unused columns
        double ns2 = 0;
        for (std::size_t r : free_) {
            double v = a[r];
            const double* Cr = C_.row(r);
            for (std::size_t t = 0; t < T; ++t) v += a[piv_[t]] * Cr[t];
            s_[r] = v;
            ns2 += v * v;
        }
        const double ri = dot(a, x_.data(), n_) - b;   // how much the equation is violated now
        if (std::sqrt(ns2) <= dep_tol_ * std::max(na, 1e-300)) {
            const double scale = std::fabs(b) + na * norm(x_.data(), n_);
            return std::fabs(ri) <= res_tol_ * std::max(scale, 1e-300) ? Status::Redundant : Status::Incompatible;
        }
        // pivot = unused column with the largest |s_r| (implicit LX)
        std::size_t kpos = 0;
        double best = -1;
        for (std::size_t q = 0; q < free_.size(); ++q)
            if (std::fabs(s_[free_[q]]) > best) best = std::fabs(s_[free_[q]]), kpos = q;
        const std::size_t k = free_[kpos];
        const double sk = s_[k], alpha = ri / sk;
        for (std::size_t t = 0; t < T; ++t) pk_[t] = C_(k, t);
        x_[k] -= alpha;
        for (std::size_t t = 0; t < T; ++t) x_[piv_[t]] -= alpha * pk_[t];
        for (std::size_t r : free_) {
            if (r == k) continue;
            const double f = s_[r] / sk;
            double* Cr = C_.row(r);
            for (std::size_t t = 0; t < T; ++t) Cr[t] -= f * pk_[t];
            Cr[T] = -f;
        }
        if (removable_) {
            // The same exchange on B^{-1}.  With w = B^{-T} a_B the new equation reads
            // y_new = w^T y + s^T x_free;  solve it for x_k and substitute in the other rows.
            Vector w(T, 0.0);
            for (std::size_t t = 0; t < T; ++t)
                for (std::size_t j = 0; j < T; ++j) w[j] += a[piv_[t]] * Binv_(t, j);
            for (std::size_t t = 0; t < T; ++t) {
                const double f = pk_[t] / sk;
                for (std::size_t j = 0; j < T; ++j) Binv_(t, j) -= f * w[j];
                Binv_(t, T) = f;
            }
            for (std::size_t j = 0; j < T; ++j) Binv_(T, j) = -w[j] / sk;
            Binv_(T, T) = 1.0 / sk;
        }
        free_.erase(free_.begin() + static_cast<std::ptrdiff_t>(kpos));
        piv_.push_back(k);
        return Status::Added;
    }
    Status add_equation(const Vector& a, double b) { return add_equation(a.data(), b); }

    // Remove the i-th equation among those ACCEPTED as new (0-based, order of insertion; redundant
    // ones were never stored, so they do not count and do not come back).  The others keep their
    // order.  x does not change: it still satisfies all the equations left.
    void remove_equation(std::size_t i) {
        if (!removable_) throw std::logic_error("absla::IncrementalLX: construct with removable = true");
        const std::size_t T = piv_.size(), last = T - 1;
        if (i >= T) throw std::out_of_range("absla::IncrementalLX::remove_equation: no such equation");
        std::size_t q = 0;                                  // the unknown that becomes free
        for (std::size_t t = 1; t < T; ++t)
            if (std::fabs(Binv_(t, i)) > std::fabs(Binv_(q, i))) q = t;
        const double pivot = Binv_(q, i);
        const std::size_t column = piv_[q];
        // Row q of the table solved for y_i, substituted in the other rows t: subtract f_t * row q.
        Vector f(T);
        for (std::size_t t = 0; t < T; ++t) f[t] = Binv_(t, i) / pivot;
        for (std::size_t t = 0; t < T; ++t) {
            if (t == q) continue;
            for (std::size_t j = 0; j < T; ++j) Binv_(t, j) -= f[t] * Binv_(q, j);
        }
        for (std::size_t r : free_) {
            double* Cr = C_.row(r);
            const double g = Cr[q];
            for (std::size_t t = 0; t < T; ++t) Cr[t] -= f[t] * g;   // entry q is discarded below
            Cr[q] = Cr[last];                               // close the gap: the last pivot takes place q
        }
        double* Cq = C_.row(column);                        // the new free unknown: x_t = ... + f_t x_q
        for (std::size_t t = 0; t < T; ++t) Cq[t] = f[t];
        Cq[q] = Cq[last];
        for (std::size_t j = 0; j < T; ++j) Binv_(q, j) = Binv_(last, j);
        piv_[q] = piv_[last];
        piv_.pop_back();
        for (std::size_t t = 0; t < last; ++t)              // drop column i, keeping the order
            for (std::size_t j = i; j < last; ++j) Binv_(t, j) = Binv_(t, j + 1);
        free_.push_back(column);
    }

    const Vector& x() const { return x_; }                 // satisfies every accepted equation
    std::size_t rank() const { return piv_.size(); }
    // Columns span Null(A_so_far):  A Z = 0,  all solutions are x + Z q.
    Matrix null_space() const {
        Matrix Z(n_, free_.size());
        for (std::size_t q = 0; q < free_.size(); ++q) {
            const std::size_t r = free_[q];
            Z(r, q) = 1.0;
            for (std::size_t t = 0; t < piv_.size(); ++t) Z(piv_[t], q) = C_(r, t);
        }
        return Z;
    }
    // Z^T g, one entry per free unknown (for the gradient g of a function: the REDUCED GRADIENT).
    // Equal to the nonzero part of H g, without forming H or Z.
    Vector reduce(const Vector& g) const {
        Vector q(free_.size());
        for (std::size_t j = 0; j < free_.size(); ++j) {
            q[j] = g[free_[j]];
            const double* Cr = C_.row(free_[j]);
            for (std::size_t t = 0; t < piv_.size(); ++t) q[j] += Cr[t] * g[piv_[t]];
        }
        return q;
    }
    // Z q = H^T q: a direction along which the accepted equations keep their values.
    Vector expand(const Vector& q) const {
        Vector d(n_, 0.0);
        for (std::size_t j = 0; j < free_.size(); ++j) {
            d[free_[j]] = q[j];
            const double* Cr = C_.row(free_[j]);
            for (std::size_t t = 0; t < piv_.size(); ++t) d[piv_[t]] += Cr[t] * q[j];
        }
        return d;
    }
    // lambda = B^{-T} g_B: the coefficients of g = A^T lambda, exact on the pivot columns (these are
    // the multipliers of the reduced gradient method).  Needs removable = true.
    Vector multipliers(const Vector& g) const {
        if (!removable_) throw std::logic_error("absla::IncrementalLX: construct with removable = true");
        Vector lambda(piv_.size(), 0.0);
        for (std::size_t t = 0; t < piv_.size(); ++t)
            for (std::size_t j = 0; j < piv_.size(); ++j) lambda[j] += Binv_(t, j) * g[piv_[t]];
        return lambda;
    }

    // The direction u with  a_i^T u = 1  and  a_j^T u = 0  for the other accepted equations: moving
    // along u changes the value of equation i only.  Column i of B^{-1}.  Needs removable = true.
    Vector release_direction(std::size_t i) const {
        if (!removable_) throw std::logic_error("absla::IncrementalLX: construct with removable = true");
        if (i >= piv_.size()) throw std::out_of_range("absla::IncrementalLX::release_direction: no such equation");
        Vector u(n_, 0.0);
        for (std::size_t t = 0; t < piv_.size(); ++t) u[piv_[t]] = Binv_(t, i);
        return u;
    }

private:
    std::size_t n_;
    double dep_tol_, res_tol_;
    bool removable_;
    Matrix C_;                         // compact Abaffian block (see implicit_lx.hpp)
    Matrix Binv_;                      // if removable_: row t = pivot unknown piv_[t], column = equation
    Vector x_, s_, pk_;
    std::vector<std::size_t> free_, piv_;
};

}  // namespace absla

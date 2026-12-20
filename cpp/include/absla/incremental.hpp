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
// USAGE
//   IncrementalLX s(n);
//   auto status = s.add_equation(a, b);      // a points to n doubles
//   s.x(); s.rank(); s.null_space();
#pragma once
#include "implicit_lx.hpp"

namespace absla {

class IncrementalLX {
public:
    enum class Status { Added, Redundant, Incompatible };

    explicit IncrementalLX(std::size_t n, double dep_tol = 1e-10, double res_tol = 1e-8)
        : n_(n), dep_tol_(resolve_tol(dep_tol, n, n)), res_tol_(res_tol), C_(n, n), x_(n, 0.0), s_(n, 0.0), pk_(n, 0.0) {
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
        free_.erase(free_.begin() + static_cast<std::ptrdiff_t>(kpos));
        piv_.push_back(k);
        return Status::Added;
    }
    Status add_equation(const Vector& a, double b) { return add_equation(a.data(), b); }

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

private:
    std::size_t n_;
    double dep_tol_, res_tol_;
    Matrix C_;                         // compact Abaffian block (see implicit_lx.hpp)
    Vector x_, s_, pk_;
    std::vector<std::size_t> free_, piv_;
};

}  // namespace absla

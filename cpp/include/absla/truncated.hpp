// truncated.hpp - TRUNCATED ABS methods: only the last vectors are kept, and the method becomes iterative.
//
// =============================================================================================
// THE METHOD
// =============================================================================================
// The Bodon form of the scaled ABS class (H_1 = I, z_k and w_k parallel) builds the search direction of step k from the
// previous ones instead of the matrix H:
//        p = z_k ;     for j = 1 .. k-1 :   p <- p - (v_j^T A p) / (v_j^T A p_j) p_j
//        x <- x - (v_k^T A x - v_k^T b) / (v_k^T A p) p .
// If the loop runs only over the LAST j's the memory is limited, the method no longer ends after n steps, and the
// equations are used again and again (v_{k+n} = v_k), one SWEEP after the other.  This is algorithm ABS(m) of section 6 of
// Spedicato, Xia, Bodon, Del Popolo (arXiv math/0105074), who refer to Spedicato and Li (2000) for the convergence.
//
//   member                     v_k         z_k     memory = 1 is             memory = n is, after one sweep
//   ImplicitLu                 e_i         e_i     Gauss-Seidel              Gaussian elimination without pivots
//   Huang                      A^{-T} p_k  a_i     Kaczmarz                  the solution of minimum norm
//   HuangUnscaled              e_i         a_i     the same                  the same
//   ImplicitQr                 A p_k       e_j     De la Garza               the least-squares solution (rank n)
//
// THE NAME "MEMORY".  Here it is the number of directions in use INCLUDING the one of the present step: with memory = 1
// the loop is empty.  In the paper t = max(1, k-m), so that m = 1, as printed, still uses p_{k-1}, and the three
// classical methods would be m = 0.  Its text ("m available storage vectors") agrees with our definition.
//
// TWO FORMS OF HUANG.  With all the directions v_k = e_k and v_k = A^{-T} p_k give the same method, with some of them they do not.
//   v_k = A^{-T} p_k   is the choice (31) of the paper with Y = I, the one of its convergence theorem.  The p_j in the window are
//                      orthogonal, every step reduces ||x - x*||, and the method cannot diverge.  No A^{-T} is needed:
//                           v_j^T A p = p_j^T p ,        v_k^T (A x - b) = a_k^T x - b_k ,
//                      the second because v_k = e_k - sum c_j v_j and x already satisfies the scaled equations of the window.
//   v_k = e_k          the K last equations are satisfied exactly, but p_k is an oblique projection and the method CAN DIVERGE
//                      for intermediate K: measured on a Poisson matrix (docs/TRUNCATED.md).
// The same warning holds for ImplicitLu with K > 1: there is no proof of convergence.  ImplicitQr is the choice Y = A^T A:
// every step reduces ||A x - b||.
//
// RESTART instead of truncation: after K steps all the directions are forgotten.  With Huang this is block Kaczmarz
// with blocks of K equations.
//
// COST.  Vectors are sparse.  A direction has the nonzeros of all those it was made from, so it fills as K grows: the
// time of a sweep grows faster than K.  `operations` counts the multiplications.
//
// DEPENDENT EQUATIONS.  If the new part of an equation is only rounding noise (always the case for K > n, when the window
// contains the same equation twice) the step is skipped.  ImplicitLu needs v_k^T A p != 0: otherwise the step is also
// skipped, and nothing is said about convergence.
// =============================================================================================
#pragma once
#include <deque>

#include "sparse.hpp"

namespace absla {

enum class TruncatedMember { ImplicitLu, Huang, HuangUnscaled, ImplicitQr };

struct TruncatedOptions {
    std::size_t memory = 1;           // directions in use at each step, the new one included
    bool restart = false;             // forget all of them every `memory` steps, instead of the oldest one at each step
    double tol = 1e-8;                // stop when  ||A x - b|| <= tol ||b||   (ImplicitQr: ||A^T (A x - b)|| <= tol ||A^T b||)
    std::size_t max_sweeps = 10000;
    double dep_tol = 1e-10;           // a step is skipped if |v^T A p| <= dep_tol ||A^T v|| ||z||
};

struct TruncatedResult {
    Vector x;
    bool converged = false;
    std::size_t sweeps = 0;           // passes over the equations (ImplicitQr: over the unknowns)
    std::size_t skipped = 0;          // steps skipped in the last sweep
    double operations = 0;            // multiplications of the steps
    std::vector<double> history;      // the stopping measure, relative, before the first sweep and after each one
};

namespace detail {
struct SparseVector {
    std::vector<std::size_t> index;
    std::vector<double> value;
};
// A dense vector that knows where its nonzeros are, so that emptying it does not cost n.
struct Accumulator {
    Vector value;
    std::vector<unsigned char> present;
    std::vector<std::size_t> index;
    explicit Accumulator(std::size_t n) : value(n, 0.0), present(n, 0) {}
    void add(std::size_t j, double t) {
        if (!present[j]) present[j] = 1, index.push_back(j);
        value[j] += t;
    }
    void subtract(double c, const SparseVector& v) {
        for (std::size_t q = 0; q < v.index.size(); ++q) add(v.index[q], -c * v.value[q]);
    }
    double dot(const SparseVector& v) const {
        double s = 0;
        for (std::size_t q = 0; q < v.index.size(); ++q) s += v.value[q] * value[v.index[q]];
        return s;
    }
    double row_dot(const SparseMatrix& A, std::size_t i) const { return A.row_dot(i, value.data()); }
    SparseVector take() {              // the vector, leaving this one empty
        SparseVector v;
        for (std::size_t j : index) {
            if (value[j] != 0.0) v.index.push_back(j), v.value.push_back(value[j]);
            value[j] = 0.0;
            present[j] = 0;
        }
        index.clear();
        return v;
    }
};
inline SparseMatrix transposed(const SparseMatrix& A) {
    std::vector<std::tuple<std::size_t, std::size_t, double>> t;
    t.reserve(A.nnz());
    for (std::size_t i = 0; i < A.rows; ++i)
        for (std::size_t q = A.row_ptr[i]; q < A.row_ptr[i + 1]; ++q) t.emplace_back(A.col[q], i, A.val[q]);
    return SparseMatrix::from_triplets(A.cols, A.rows, std::move(t));
}
}  // namespace detail

// A x = b.  ImplicitLu needs a square A (and nonzero denominators, for instance a dominant diagonal).  The two Huang: any shape,
// for compatible systems.  ImplicitQr: least squares, any shape.
inline TruncatedResult solve_truncated(const SparseMatrix& A, const Vector& b, TruncatedMember member,
                                       const TruncatedOptions& opt = {}, Vector x0 = {}) {
    const std::size_t m = A.rows, n = A.cols;
    if (b.size() != m) throw std::invalid_argument("absla::solve_truncated: size of b != rows of A");
    if (!x0.empty() && x0.size() != n) throw std::invalid_argument("absla::solve_truncated: size of x0 != cols of A");
    if (opt.memory == 0) throw std::invalid_argument("absla::solve_truncated: memory must be at least 1");
    if (member == TruncatedMember::ImplicitLu && m != n)
        throw std::invalid_argument("absla::solve_truncated: ImplicitLu needs a square matrix");
    const bool qr = member == TruncatedMember::ImplicitQr, huang = member == TruncatedMember::Huang;
    TruncatedResult res;
    res.x = x0.empty() ? Vector(n, 0.0) : std::move(x0);
    const SparseMatrix columns = qr ? detail::transposed(A) : SparseMatrix();

    // The present residual A x - b.  ImplicitQr updates it at each step; the others compute one element of it.
    Vector r = matvec(A, res.x);
    for (std::size_t i = 0; i < m; ++i) r[i] -= b[i];
    const double scale = qr ? norm(matTvec(A, b)) : norm(b);
    const auto measure = [&] {
        if (qr) return norm(matTvec(A, r));
        r = matvec(A, res.x);
        for (std::size_t i = 0; i < m; ++i) r[i] -= b[i];
        return norm(r);
    };
    const auto finished = [&] {
        const double t = measure(), relative = scale > 0 ? t / scale : t;
        res.history.push_back(relative);
        return relative <= opt.tol;
    };
    if (finished()) {
        res.converged = true;
        return res;
    }

    struct Kept {                      // a previous direction
        std::size_t equation;
        detail::SparseVector p, v;     // v = A p, ImplicitQr only
        double denominator;            // v_j^T A p_j
    };
    std::deque<Kept> window;
    detail::Accumulator p(n), v(qr ? m : 0);
    const std::size_t steps = qr ? n : m;
    std::size_t since_restart = 0;
    while (res.sweeps < opt.max_sweeps) {
        res.skipped = 0;
        for (std::size_t i = 0; i < steps; ++i) {
            if (opt.restart && since_restart == opt.memory) window.clear(), since_restart = 0;
            ++since_restart;
            while (window.size() > opt.memory - 1) window.pop_front();
            // ---- z -------------------------------------------------------------------------------------
            double size = 0;                                   // ||A^T v|| ||z||, the measure of the denominator
            if (huang || member == TruncatedMember::HuangUnscaled) {
                for (std::size_t q = A.row_ptr[i]; q < A.row_ptr[i + 1]; ++q) p.add(A.col[q], A.val[q]);
                size = std::pow(A.row_norm(i), 2);
            } else {
                p.add(i, 1.0);
                if (qr) {
                    for (std::size_t q = columns.row_ptr[i]; q < columns.row_ptr[i + 1]; ++q) v.add(columns.col[q], columns.val[q]);
                    size = std::pow(columns.row_norm(i), 2);   // here v^T A p = ||A p||^2
                } else {
                    size = A.row_norm(i);
                }
            }
            // ---- p: independent of the previous equations -------------------------------------------------
            for (const Kept& k : window) {
                const double c = (qr ? v.dot(k.v) : huang ? p.dot(k.p) : p.row_dot(A, k.equation)) / k.denominator;
                res.operations += double(qr ? k.v.index.size() : huang ? k.p.index.size() : A.row_ptr[k.equation + 1] - A.row_ptr[k.equation]);
                if (c == 0.0) continue;
                p.subtract(c, k.p);
                if (qr) v.subtract(c, k.v);
                res.operations += double(k.p.index.size() + (qr ? k.v.index.size() : 0));
            }
            Kept now{i, {}, {}, 0.0};
            double tau = 0;                                     // v^T (A x - b)
            if (qr) {
                now.v = v.take();
                for (std::size_t q = 0; q < now.v.index.size(); ++q) {
                    tau += now.v.value[q] * r[now.v.index[q]];
                    now.denominator += now.v.value[q] * now.v.value[q];
                }
                res.operations += 3.0 * double(now.v.index.size());
            } else {
                if (huang) for (std::size_t j : p.index) now.denominator += p.value[j] * p.value[j];
                else now.denominator = p.row_dot(A, i);
                tau = A.row_dot(i, res.x.data()) - b[i];
                res.operations += 2.0 * double(A.row_ptr[i + 1] - A.row_ptr[i]);
            }
            now.p = p.take();
            if (!(std::fabs(now.denominator) > opt.dep_tol * size)) {
                ++res.skipped;
                continue;
            }
            // ---- x -------------------------------------------------------------------------------------------
            const double alpha = tau / now.denominator;
            for (std::size_t q = 0; q < now.p.index.size(); ++q) res.x[now.p.index[q]] -= alpha * now.p.value[q];
            if (qr) for (std::size_t q = 0; q < now.v.index.size(); ++q) r[now.v.index[q]] -= alpha * now.v.value[q];
            res.operations += double(now.p.index.size());
            if (opt.memory > 1) window.push_back(std::move(now));
        }
        ++res.sweeps;
        if (finished()) {
            res.converged = true;
            return res;
        }
        if (!std::isfinite(res.history.back()) || res.skipped == steps) return res;   // diverged, or nothing can be done
    }
    return res;
}

inline TruncatedResult solve_truncated(const Matrix& A, const Vector& b, TruncatedMember member, const TruncatedOptions& opt = {},
                                       Vector x0 = {}) {
    return solve_truncated(SparseMatrix::from_dense(A), b, member, opt, std::move(x0));
}

}  // namespace absla

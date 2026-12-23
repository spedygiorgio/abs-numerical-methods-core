// blocked_lx.hpp - BLOCKED (cache-friendly) compact implicit LX.
//
// WHY
//   The compact implicit LX of implicit_lx.hpp does, for every equation, one pass over the whole
//   compact block C (n x T numbers) to compute s = H a and another pass to update it.  Those are
//   matrix-VECTOR operations: they are limited by memory traffic, because every number of C is
//   read from memory twice per equation.  LAPACK's LU wins by BLOCKING: it handles `b` rows at
//   once, so C is read and written once per b equations (matrix-MATRIX operations).
//
//   This file does the same for ABS.  The result is the SAME algorithm (same pivots, same
//   solution up to rounding); only the order of the arithmetic changes.
//
// THE IDEA (a "panel" = b consecutive equations a_1 .. a_b)
//   Let C0 be the compact block at the start of the panel and T0 the number of pivots so far.
//   1. For ALL panel rows at once compute the "base" vector
//          base_j(r) = a_j(r) + sum_{t<T0} a_j(piv[t]) C0(r,t)         (read C0 once for b rows)
//   2. Process the panel rows one by one but DO NOT touch C0.  The effect of the pivots chosen
//      inside the panel is kept apart:
//        * f_l(r) = s_r / s_k   (the multiplier of in-panel step l, one number per free column r),
//        * pkold_l = row k_l of the (virtually updated) C0 part,
//        * a small n x b array B holding the new columns created inside the panel.
//      With these, the exact s of the next row is
//          s_r = base_j(r) - sum_l f_l(r) gamma_l + sum_l a_j(k_l) B(r,l),   gamma_l = a_j(piv[0..T0)) . pkold_l
//      which costs only O(n * (number of steps already done in the panel)).
//   3. At the end of the panel apply ALL the deferred updates of C0 in one sweep:
//          C0(r,t) -= sum_l f_l(r) pkold_l(t),     and copy B as the new columns of C.
//
// LIMITS
//   Factors (P, L) are not produced here (use solve_implicit if you need them); the null-space
//   basis, redundant-row detection, incompatibility detection are supported.  Always uses column
//   pivoting (implicit LX).  Compile with -fopenmp to also use several threads.
#pragma once
#include "implicit_lx.hpp"

namespace absla {

inline ImplicitResult solve_implicit_blocked(const Matrix& A, const Vector& b, ImplicitOptions opt = {},
                                             std::size_t block = 24, Vector x0 = {}) {
    const std::size_t m = A.rows, n = A.cols;
    if (b.size() != m) throw std::invalid_argument("absla::solve_implicit_blocked: size of b != rows of A");
    if (opt.factors) throw std::invalid_argument("absla::solve_implicit_blocked: factors not supported, use solve_implicit");
    opt.dep_tol = resolve_tol(opt.dep_tol, m, n);   // negative (auto_tol) -> adaptive value
    block = std::max<std::size_t>(block, 1);
    ImplicitResult res;
    res.x = x0.empty() ? Vector(n, 0.0) : std::move(x0);
    if (res.x.size() != n) throw std::invalid_argument("absla::solve_implicit_blocked: size of x0 != cols of A");

    double largest_x = norm(res.x);                      // see equation_holds
    const std::size_t cap = std::min(m, n);
    Matrix C(n, cap);                                    // compact block, as in implicit_lx.hpp
    std::vector<std::size_t> free_cols(n);
    for (std::size_t j = 0; j < n; ++j) free_cols[j] = j;
    std::vector<std::size_t>& piv = res.pivots;
    Vector s(n, 0.0);

    std::vector<Vector> base(block, Vector(n));          // base_j(r) for the rows of the panel
    std::vector<Vector> f(block, Vector(n));             // f_l(r): multipliers of in-panel steps
    std::vector<Vector> pkold(block);                    // pk_l on the T0 old pivot columns
    std::vector<std::size_t> kk(block);                  // pivot columns chosen inside the panel
    Matrix B(n, block);                                  // new columns created inside the panel
    std::vector<Vector> Apiv(block);

    bool stop = false;
    for (std::size_t i0 = 0; i0 < m && !stop; i0 += block) {
        const std::size_t nb = std::min(block, m - i0);
        const std::size_t T0 = piv.size();
        // ---- step 1: base vectors for all rows of the panel (C read once for the whole panel) ----
        for (std::size_t j = 0; j < nb; ++j) {
            const double* a = A.row(i0 + j);
            Apiv[j].resize(T0);
            for (std::size_t t = 0; t < T0; ++t) Apiv[j][t] = a[piv[t]];
        }
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
        for (std::ptrdiff_t q = 0; q < static_cast<std::ptrdiff_t>(free_cols.size()); ++q) {
            const std::size_t r = free_cols[q];
            const double* Cr = C.row(r);
            // Register tiling: 4 panel rows at a time share every load of C's row (5 loads per 4
            // multiply-adds instead of 8), which is the poor man's version of a GEMM micro-kernel.
            std::size_t j = 0;
            for (; j + 4 <= nb; j += 4) {
                const double *p0 = Apiv[j].data(), *p1 = Apiv[j + 1].data(), *p2 = Apiv[j + 2].data(), *p3 = Apiv[j + 3].data();
                double a0 = 0, a1 = 0, a2 = 0, a3 = 0;
                for (std::size_t t = 0; t < T0; ++t) {
                    const double c = Cr[t];
                    a0 += p0[t] * c; a1 += p1[t] * c; a2 += p2[t] * c; a3 += p3[t] * c;
                }
                base[j][r] = A(i0 + j, r) + a0;
                base[j + 1][r] = A(i0 + j + 1, r) + a1;
                base[j + 2][r] = A(i0 + j + 2, r) + a2;
                base[j + 3][r] = A(i0 + j + 3, r) + a3;
            }
            for (; j < nb; ++j) {                       // leftover rows of the panel
                double acc = A(i0 + j, r);
                const double* ap = Apiv[j].data();
                for (std::size_t t = 0; t < T0; ++t) acc += ap[t] * Cr[t];
                base[j][r] = acc;
            }
        }
        // ---- step 2: the rows of the panel one at a time, C untouched ----
        std::size_t e = 0;                                // steps executed inside this panel
        for (std::size_t j = 0; j < nb; ++j) {
            const std::size_t i = i0 + j;
            const double* a = A.row(i);
            const double na = norm(a, n);
            // gamma_l = a(piv[0..T0)) . pkold_l  and the in-panel coefficients a(k_l)
            Vector gamma(e), ak(e);
            for (std::size_t l = 0; l < e; ++l) {
                double g = 0;
                for (std::size_t t = 0; t < T0; ++t) g += Apiv[j][t] * pkold[l][t];
                gamma[l] = g;
                ak[l] = a[kk[l]];
            }
            for (std::size_t r : free_cols) {
                double v = base[j][r];
                const double* Br = B.row(r);
                for (std::size_t l = 0; l < e; ++l) v += -f[l][r] * gamma[l] + ak[l] * Br[l];
                s[r] = v;
            }
            const double ri = dot(a, res.x.data(), n) - b[i];
            if (free_cols.empty() || norm_at(s, free_cols) <= opt.dep_tol * std::max(na, 1e-300)) {
                if (detail::equation_holds(ri, b[i], na, norm(res.x), opt.res_tol, largest_x)) { res.dependent_rows.push_back(i); continue; }
                res.compatible = false; res.failed_row = i; res.message = "incompatible system"; stop = true; break;
            }
            std::size_t kpos = 0;
            double best = -1;
            for (std::size_t q = 0; q < free_cols.size(); ++q)
                if (std::fabs(s[free_cols[q]]) > best) best = std::fabs(s[free_cols[q]]), kpos = q;
            const std::size_t k = free_cols[kpos];
            const double sk = s[k], alpha = ri / sk;
            // pk on the old pivot columns: current row k of C0 with the in-panel updates applied
            Vector pko(T0);
            for (std::size_t t = 0; t < T0; ++t) {
                double v = C(k, t);
                for (std::size_t l = 0; l < e; ++l) v -= f[l][k] * pkold[l][t];
                pko[t] = v;
            }
            Vector pkb(e);                                // pk on the in-panel pivot columns
            for (std::size_t l = 0; l < e; ++l) pkb[l] = B(k, l);
            // move x so that equation i holds
            res.x[k] -= alpha;
            for (std::size_t t = 0; t < T0; ++t) res.x[piv[t]] -= alpha * pko[t];
            for (std::size_t l = 0; l < e; ++l) res.x[kk[l]] -= alpha * pkb[l];
            largest_x = std::max(largest_x, norm(res.x));
            // record the multipliers and update the small array B
            for (std::size_t r : free_cols) {
                if (r == k) continue;
                const double fr = s[r] / sk;
                f[e][r] = fr;
                double* Br = B.row(r);
                for (std::size_t l = 0; l < e; ++l) Br[l] -= fr * pkb[l];
                Br[e] = -fr;
            }
            kk[e] = k;
            pkold[e] = std::move(pko);
            free_cols.erase(free_cols.begin() + static_cast<std::ptrdiff_t>(kpos));
            res.rows.push_back(i);
            ++res.rank;
            ++e;
        }
        // ---- step 3: apply all deferred updates to C in ONE sweep, append the new columns ----
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
        for (std::ptrdiff_t q = 0; q < static_cast<std::ptrdiff_t>(free_cols.size()); ++q) {
            const std::size_t r = free_cols[q];
            double* Cr = C.row(r);
            std::size_t l = 0;
            for (; l + 4 <= e; l += 4) {                // 4 deferred updates per sweep of the row
                const double f0 = f[l][r], f1 = f[l + 1][r], f2 = f[l + 2][r], f3 = f[l + 3][r];
                const double *k0 = pkold[l].data(), *k1 = pkold[l + 1].data(), *k2 = pkold[l + 2].data(), *k3 = pkold[l + 3].data();
                for (std::size_t t = 0; t < T0; ++t) Cr[t] -= f0 * k0[t] + f1 * k1[t] + f2 * k2[t] + f3 * k3[t];
            }
            for (; l < e; ++l) {
                const double fl = f[l][r];
                const double* pk = pkold[l].data();
                for (std::size_t t = 0; t < T0; ++t) Cr[t] -= fl * pk[t];
            }
            for (std::size_t l2 = 0; l2 < e; ++l2) Cr[T0 + l2] = B(r, l2);
        }
        for (std::size_t l = 0; l < e; ++l) piv.push_back(kk[l]);
    }
    if (opt.null_space) {
        res.Z = Matrix(n, free_cols.size());
        for (std::size_t q = 0; q < free_cols.size(); ++q) {
            const std::size_t r = free_cols[q];
            res.Z(r, q) = 1.0;
            for (std::size_t t = 0; t < piv.size(); ++t) res.Z(piv[t], q) = C(r, t);
        }
    }
    return res;
}

}  // namespace absla

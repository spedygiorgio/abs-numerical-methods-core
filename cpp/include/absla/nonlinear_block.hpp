// nonlinear_block.hpp - the SCALED BLOCK nonlinear ABS algorithm for F(x) = 0 (Algorithms 15 and 16 of chapter 13
// of Abaffy and Spedicato, "ABS Projection Algorithms", 1989; due to Abaffy and Galantai, 1986).
//
// ------------------------------------------------------------------------------------------------
// THE METHOD
// ------------------------------------------------------------------------------------------------
// nonlinear.hpp takes one equation at a time.  Here a major iteration (cycle) takes BLOCKS of equations, of sizes
// m_1 + ... + m_r = n.  Starting from y_1 = x_i and H_1 = I, for each block k:
//
//     u_k                 point where the derivatives are taken: any convex combination of y_1, ..., y_k
//     C_k = V_k^T A(u_k)  the m_k rows of the (scaled) Jacobian A; V_k is n by m_k
//     P_k = H_k^T Z_k     m_k search directions
//     y_{k+1} = y_k - P_k (C_k P_k)^{-1} V_k^T F(y_k)        (13.9), (13.10)
//     H_{k+1} = H_k - H_k C_k^T (P_k^T C_k^T)^{-1} P_k^T     (13.11)
//
// and x_{i+1} = y_{r+1}.  One block of size n gives Newton's method; blocks of size one give the equation by equation
// methods (Brown, Brent).  In between, the equations of a block are taken at the same point, which suits systems whose
// equations are cheaper to compute in groups.  Theorem 13.1: local convergence of order 1 + alpha (alpha is the
// exponent of the continuity of the Jacobian, usually 1: quadratic).  Theorem 13.4: the same for P_k = A(u_k)^T V_k
// and for V_k = A(u_k) P_k, with V well conditioned.
//
// WHAT CAN BE CHOSEN
//   blocks         sizes m_k (or one size for all)
//   directions     BlockDirections::Huang       P_k orthonormal in the range of H_k C_k^T (Huang; nonlinear Brent)
//                  BlockDirections::ImplicitLU  Z_k = unit vectors, chosen by pivoting (nonlinear implicit LU, Brown)
//                  BlockDirections::Conjugate   V_k = A(u_k) P_k with V_k orthonormal (nonlinear implicit QR, the
//                                               "minimum A^T A iterations" type).  It chooses V itself and needs the
//                                               whole Jacobian and the whole F at every block.
//   point_weight   u_k = (1 - w) y_1 + w y_k.  w = 1 (default): the newest point; w = 0: every row at x_i, but F at
//                  y_k (this is not RowPoint::Frozen of nonlinear.hpp, which also linearises F)
//   scaling        optional nonsingular n by n matrix V; its columns, block by block, are the V_k (needs all of A and
//                  F).  Empty: V = I, the equations themselves, only those of the block are evaluated.
//   pivot_equations  with ImplicitLU and blocks of size one: the variables stay in their order and the next EQUATION
//                  is the one with the largest pivot (the variant of section 13.6, (13.73)); it evaluates the
//                  gradients of all the remaining equations at every step
//
// A row whose part H_k c is below dep_tol ||c|| is skipped, as test (13.74) of the book.  The options of
// nonlinear.hpp apply (stopping rules, finite differences, line search); Derivatives::ReducedFiniteDifference is
// treated as FiniteDifference and row_point is not used.
#pragma once
#include <algorithm>
#include <numeric>

#include "nonlinear.hpp"

namespace absla {

enum class BlockDirections { Huang, ImplicitLU, Conjugate };

struct BlockNonlinearOptions {
    BlockDirections directions = BlockDirections::Huang;
    std::size_t block_size = 1;         // size of every block (the last one may be smaller)
    std::vector<std::size_t> blocks;    // or the size of each block; they must add up to n
    double point_weight = 1.0;          // w in u_k = (1 - w) y_1 + w y_k, between 0 and 1
    Matrix scaling;                     // V, n by n; empty = identity
    bool pivot_equations = false;       // see above
    NonlinearOptions base;
};

namespace detail_nl {

// Solve M d = r by Gaussian elimination with partial pivoting.  false if M is singular.
inline bool solve_small(Matrix M, Vector& d) {
    const std::size_t m = d.size();
    for (std::size_t k = 0; k < m; ++k) {
        std::size_t piv = k;
        for (std::size_t r = k + 1; r < m; ++r)
            if (std::fabs(M(r, k)) > std::fabs(M(piv, k))) piv = r;
        if (!(std::fabs(M(piv, k)) > 0.0)) return false;
        if (piv != k) {
            for (std::size_t c = 0; c < m; ++c) std::swap(M(k, c), M(piv, c));
            std::swap(d[k], d[piv]);
        }
        for (std::size_t r = k + 1; r < m; ++r) {
            const double f = M(r, k) / M(k, k);
            for (std::size_t c = k + 1; c < m; ++c) M(r, c) -= f * M(k, c);
            d[r] -= f * d[k];
        }
    }
    for (std::size_t k = m; k-- > 0;) {
        for (std::size_t c = k + 1; c < m; ++c) d[k] -= M(k, c) * d[c];
        d[k] /= M(k, k);
    }
    return true;
}

// Subtract from v its components along the orthonormal vectors Q, twice (modified Gram-Schmidt with
// reorthogonalisation).  If `twin` is given, the same combinations of W are subtracted from it.
inline void orthogonalise(const std::vector<Vector>& Q, Vector& v, const std::vector<Vector>* W = nullptr,
                          Vector* twin = nullptr) {
    for (int pass = 0; pass < 2; ++pass)
        for (std::size_t j = 0; j < Q.size(); ++j) {
            const double c = dot(Q[j], v);
            for (std::size_t i = 0; i < v.size(); ++i) v[i] -= c * Q[j][i];
            if (twin)
                for (std::size_t i = 0; i < twin->size(); ++i) (*twin)[i] -= c * (*W)[j][i];
        }
}

// One cycle of Algorithm 15.  Returns false on a breakdown.
inline bool block_sweep(Evaluator& ev, Vector& y, const BlockNonlinearOptions& opt,
                        const std::vector<std::size_t>& sizes) {
    const std::size_t n = y.size();
    NonlinearStats& st = ev.st;
    const Vector y1 = y;
    const double w = opt.point_weight;
    const bool conjugate = opt.directions == BlockDirections::Conjugate;
    const bool full = conjugate || opt.scaling.rows == n;  // needs all of A and F at every block
    Matrix H = Matrix::identity(n);
    std::vector<std::size_t> order(n), column(n);  // order of the equations; unit columns still free (LU)
    std::iota(order.begin(), order.end(), std::size_t{0});
    std::iota(column.begin(), column.end(), std::size_t{0});
    Vector u(n), a(n), Ha(n);
    std::size_t first = 0;

    // Row i of the Jacobian at u, and f_i(u), which finite differences need.
    auto row = [&](std::size_t i, double* g) {
        const double fu = ev.opt.derivatives == Derivatives::Analytic ? 0.0 : ev.f(i, u);
        ev.gradient(i, u, fu, g);
    };

    for (std::size_t m : sizes) {
        for (std::size_t i = 0; i < n; ++i) u[i] = w == 1.0 ? y[i] : (1.0 - w) * y1[i] + w * y[i];

        if (opt.pivot_equations) {  // blocks of size one: bring the best equation to position `first`
            std::size_t best = first;
            double bestval = -1.0;
            for (std::size_t q = first; q < n; ++q) {
                row(order[q], a.data());
                const double v = std::fabs(dot(H.row(first), a.data(), n));
                if (v > bestval) { bestval = v; best = q; }
            }
            std::swap(order[first], order[best]);
        }

        // C (the rows of the scaled Jacobian) and r = V^T F(y_k)
        std::vector<Vector> C, P;
        Vector r;
        if (!full) {
            for (std::size_t k = 0; k < m; ++k) {
                const std::size_t i = order[first + k];
                C.emplace_back(n);
                row(i, C.back().data());
                r.push_back(ev.f(i, y));
            }
        } else {
            Matrix A(n, n);
            for (std::size_t i = 0; i < n; ++i) row(i, A.row(i));
            const Vector Fy = ev.F(y);
            if (!conjugate) {
                for (std::size_t k = 0; k < m; ++k) {
                    Vector c(n, 0.0);
                    double s = 0.0;
                    for (std::size_t i = 0; i < n; ++i) {
                        const double v = opt.scaling(i, first + k);
                        for (std::size_t j = 0; j < n; ++j) c[j] += v * A(i, j);
                        s += v * Fy[i];
                    }
                    C.push_back(std::move(c));
                    r.push_back(s);
                }
                st.multiplications += static_cast<long long>(m * n * (n + 1));
            } else {
                // W(:, j) = A h_j, where h_j = row j of H.  QR of W with column pivoting, m columns of it:
                // V orthonormal and P = H^T Z R^{-1}, so that A P = V and C P = I.
                std::vector<Vector> W(n, Vector(n)), D(n, Vector(n));  // D: the direction behind W
                for (std::size_t j = 0; j < n; ++j) {
                    for (std::size_t c = 0; c < n; ++c) D[j][c] = H(j, c);
                    for (std::size_t i = 0; i < n; ++i) W[j][i] = dot(A.row(i), D[j].data(), n);
                }
                st.multiplications += static_cast<long long>(n * n * n);
                double scale = 0.0;
                for (double v : A.data) scale = std::max(scale, std::fabs(v));
                std::vector<Vector> V;
                std::vector<char> used(n, 0);
                for (std::size_t k = 0; k < m; ++k) {
                    std::size_t best = n;
                    double bestn = ev.opt.dep_tol * scale;
                    for (std::size_t j = 0; j < n; ++j)
                        if (!used[j] && norm(W[j]) > bestn) { bestn = norm(W[j]); best = j; }
                    if (best == n) { st.dependent_rows += static_cast<long long>(m - k); break; }
                    used[best] = 1;
                    Vector v = W[best], p = D[best];
                    orthogonalise(V, v, &P, &p);
                    const double len = norm(v);
                    if (!(len > 0.0)) return false;
                    for (double& t : v) t /= len;
                    for (double& t : p) t /= len;
                    V.push_back(v);
                    P.push_back(p);
                    for (std::size_t j = 0; j < n; ++j) {  // downdate the remaining columns
                        if (used[j]) continue;
                        const double c = dot(v, W[j]);
                        for (std::size_t i = 0; i < n; ++i) { W[j][i] -= c * v[i]; D[j][i] -= c * p[i]; }
                    }
                }
                for (const Vector& v : V) {
                    Vector c(n, 0.0);
                    for (std::size_t i = 0; i < n; ++i)
                        for (std::size_t j = 0; j < n; ++j) c[j] += v[i] * A(i, j);
                    C.push_back(std::move(c));
                    r.push_back(dot(v, Fy));
                }
                st.multiplications += static_cast<long long>(4 * m * n * n);
            }
        }
        first += m;

        // G = H C^T, column by column; the directions; rows that depend on the earlier ones are dropped.
        std::vector<Vector> G, Ck, reduced;  // reduced: the part of each G left after the earlier ones of the block
        Vector rk;
        std::vector<std::size_t> pivot_row;
        for (std::size_t k = 0; k < C.size(); ++k) {
            Vector g(n);
            for (std::size_t i = 0; i < n; ++i) g[i] = dot(H.row(i), C[k].data(), n);
            st.multiplications += static_cast<long long>(n * n);
            const double tiny = ev.opt.dep_tol * norm(C[k]);
            if (!std::isfinite(norm(g)) || !std::isfinite(r[k])) return false;
            if (opt.directions == BlockDirections::Huang) {
                Vector q = g;
                orthogonalise(P, q);
                const double len = norm(q);
                if (!(len > tiny)) { ++st.dependent_rows; continue; }
                for (double& t : q) t /= len;
                P.push_back(std::move(q));
            } else if (opt.directions == BlockDirections::ImplicitLU) {
                // eliminate with the earlier pivots of the block, then take the largest free component
                Vector e = g;
                for (std::size_t j = 0; j < reduced.size(); ++j) {
                    const double f = e[pivot_row[j]] / reduced[j][pivot_row[j]];
                    for (std::size_t i = 0; i < n; ++i) e[i] -= f * reduced[j][i];
                }
                std::size_t best = column.size();
                double bestval = tiny;
                for (std::size_t q = 0; q < column.size(); ++q) {
                    if (opt.pivot_equations && column[q] != first - 1) continue;  // variables in their order
                    if (std::fabs(e[column[q]]) > bestval) { bestval = std::fabs(e[column[q]]); best = q; }
                }
                if (best == column.size()) { ++st.dependent_rows; continue; }
                const std::size_t j = column[best];
                column.erase(column.begin() + static_cast<std::ptrdiff_t>(best));
                pivot_row.push_back(j);
                reduced.push_back(e);
                P.emplace_back(H.row(j), H.row(j) + n);
            }
            G.push_back(std::move(g));
            Ck.push_back(std::move(C[k]));
            rk.push_back(r[k]);
        }
        const std::size_t q = G.size();
        if (q == 0) continue;

        // M = C P, d = M^{-1} r, y -= P d
        Matrix M(q, q), Mt(q, q);
        for (std::size_t i = 0; i < q; ++i)
            for (std::size_t j = 0; j < q; ++j) M(i, j) = Mt(j, i) = dot(Ck[i], P[j]);
        Vector d = rk;
        if (!solve_small(M, d)) return false;
        for (std::size_t j = 0; j < q; ++j)
            for (std::size_t i = 0; i < n; ++i) y[i] -= d[j] * P[j][i];
        // H -= G M^{-T} P^T, one column of P^T at a time
        for (std::size_t c = 0; c < n; ++c) {
            Vector t(q);
            for (std::size_t j = 0; j < q; ++j) t[j] = P[j][c];
            if (!solve_small(Mt, t)) return false;
            for (std::size_t j = 0; j < q; ++j)
                for (std::size_t i = 0; i < n; ++i) H(i, c) -= G[j][i] * t[j];
        }
        st.multiplications += static_cast<long long>(2 * q * n * n + q * q * n);
    }
    for (double v : y)
        if (!std::isfinite(v)) return false;
    return true;
}

}  // namespace detail_nl

// Solve F(x) = 0 by Algorithm 15.  Example: blocks of 5 equations, nonlinear Huang:
//
//   BlockNonlinearOptions opt;  opt.block_size = 5;
//   NonlinearResult r = solve_block_nonlinear(sys, x0, opt);
inline NonlinearResult solve_block_nonlinear(const NonlinearSystem& sys, Vector x0,
                                             const BlockNonlinearOptions& options = {}, bool keep_iterates = false) {
    const std::size_t n = sys.n;
    if (n == 0 || x0.size() != n || !sys.f)
        throw std::invalid_argument("solve_block_nonlinear: inconsistent system / starting point");
    std::vector<std::size_t> sizes = options.blocks;
    if (sizes.empty()) {
        if (options.block_size == 0) throw std::invalid_argument("solve_block_nonlinear: block_size is 0");
        for (std::size_t done = 0; done < n;) {
            sizes.push_back(std::min(options.block_size, n - done));
            done += sizes.back();
        }
    }
    std::size_t total = 0;
    bool ones = true;
    for (std::size_t m : sizes) {
        if (m == 0 || m > n) throw std::invalid_argument("solve_block_nonlinear: wrong block size");
        total += m;
        ones = ones && m == 1;
    }
    if (total != n) throw std::invalid_argument("solve_block_nonlinear: the blocks must add up to n");
    if (!(options.point_weight >= 0.0 && options.point_weight <= 1.0))
        throw std::invalid_argument("solve_block_nonlinear: point_weight must be between 0 and 1");
    const Matrix& V = options.scaling;
    if (!(V.rows == 0 && V.cols == 0) && !(V.rows == n && V.cols == n))
        throw std::invalid_argument("solve_block_nonlinear: scaling must be n by n");
    if (V.rows == n && options.directions == BlockDirections::Conjugate)
        throw std::invalid_argument("solve_block_nonlinear: Conjugate chooses its own scaling");
    if (options.pivot_equations &&
        (!ones || options.directions != BlockDirections::ImplicitLU || V.rows != 0))
        throw std::invalid_argument("solve_block_nonlinear: pivot_equations needs implicit LU, blocks of size one");
    NonlinearOptions base = options.base;
    if (base.derivatives == Derivatives::ReducedFiniteDifference) base.derivatives = Derivatives::FiniteDifference;
    return detail_nl::iterate(sys, std::move(x0), base, keep_iterates, [&](detail_nl::Evaluator& ev, Vector& x) {
        return detail_nl::block_sweep(ev, x, options, sizes);
    });
}

}  // namespace absla
